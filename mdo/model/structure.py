import numpy as np
import collections
import warnings

class Structure:
    """Represents the full structural system for steel building optimization.

    Encapsulates the topology (nodes, members, member groups), section properties,
    and cost data for a steel building. Provides methods for sizing members
    (strength, stiffness, composite, connections), computing virtual work
    displacements, and performing topology optimization by iteratively removing
    low-value members while preventing mechanisms.

    The optimization loop alternates between sizing (selecting optimal W-shape
    sections per AISC criteria) and topology optimization (removing members with
    low stiffness-to-cost ratios), driven by external analysis results from
    SAP2000 or ETABS.
    """

    def __init__(self, config, sec_info, nodes, groundNodes, criticalNodes, members, memberGroups, beam_pairs, col_locations, intersectingBraces, interstoryDependencies, nonRemovable):
        """Initialize the Structure with geometry, members, and optimization state.

        Args:
            config: Configuration object with design parameters, units, and optimization settings.
            sec_info: Dictionary of section property tables keyed by section type (e.g. 'W').
            nodes: Dictionary of Node objects keyed by node ID.
            groundNodes: Set of node IDs at the ground/foundation level.
            criticalNodes: Set of node IDs where loads are applied (must remain connected).
            members: Dictionary of Member objects keyed by member ID.
            memberGroups: Dictionary with keys 'frames', 'composites', 'noncomposites',
                each containing a list of member IDs belonging to that group.
            beam_pairs: List of (top_beam_ID, bottom_beam_ID) tuples for soft-story constraints.
            col_locations: Column location data for connection design.
            intersectingBraces: Data identifying braces that intersect other members.
            interstoryDependencies: Mapping of interstory drift dependencies between floors.
            nonRemovable: List of member IDs that must not be removed during topology optimization.
        """

        def findMinMaxZ(self):
            """Compute the min/max Z-coordinates and number of floors from node elevations."""
            self.minZ = float('inf')
            self.maxZ = 0.0
            unique_Z = []
            for node_ID in self.nodes:
                z = nodes[node_ID].z
                unique_Z.append(z)
                if z < self.minZ:
                    self.minZ = z
                if z > self.maxZ:
                    self.maxZ = z
            self.n_floors = len(np.unique(unique_Z)) - 1

        self.config = config
        self.sec_info = sec_info
        self.nodes = nodes
        self.criticalNodes = criticalNodes
        self.groundNodes = groundNodes
        self.frames, self.composites, self.noncomposites = memberGroups['frames'], memberGroups['composites'], memberGroups['noncomposites']
        self.members = members
        self.intersectingBraces = intersectingBraces
        self.membersRemoved = []
        self.membersRemaining = list(members.keys()) #initialize members remaining as all members passed
        self.V = 0
        self.n_splices = 0
        self.costHistory = []
        self.nonRemovable = nonRemovable
        self.interstoryDependencies = interstoryDependencies
        self.beam_pairs = beam_pairs
        self.col_locations = col_locations
        self.filler_beams = None
        self.girders = None
        findMinMaxZ(self)

    def collinearCheck(self, member_ID_1, member_ID_2):
        """Check if two members share the same unit vector direction (i.e. are collinear).

        Args:
            member_ID_1: ID of the first member.
            member_ID_2: ID of the second member.

        Returns:
            True if both members have identical unit vectors.
        """
        member1 = self.members[member_ID_1]
        member2 = self.members[member_ID_2]
        return list(member1.unitVector) == list(member2.unitVector)

    def coplanarCheck(self, node, member_IDs):
        """Check if all members connected at a node lie in the same plane.

        Computes direction vectors from the node to the far end of each connected
        member, finds two non-collinear vectors to define a plane normal, then
        verifies all remaining vectors have zero dot product with that normal.

        Args:
            node: The Node object at the intersection.
            member_IDs: List of member IDs connected at the node.

        Returns:
            True if all members are coplanar (or if there are two or fewer members).
        """
        nMem = len(member_IDs)
        if nMem <=2:
            return True
        vector = np.zeros((nMem,3))
        for i in range(0,nMem):
            member_ID = member_IDs[i]
            member = self.members[member_ID]
            if member.start_node.ID == node.ID:
                vector[i, 0] = member.end_node.x - node.x
                vector[i, 1] = member.end_node.y - node.y
                vector[i, 2] = member.end_node.z - node.z
            elif member.end_node.ID == node.ID:
                vector[i, 0] = member.start_node.x - node.x
                vector[i, 1] = member.start_node.y - node.y
                vector[i, 2] = member.start_node.z - node.z
        # Find first non-collinear pair to establish the reference plane
        Base = None
        for i in range(nMem - 1):
            if not self.collinearCheck(member_IDs[i], member_IDs[i+1]):
                Base = np.cross(vector[i,:], vector[i+1, :])
                break
        if Base is None:
            return True  # all members are collinear, trivially coplanar

        remainingVectors = np.delete(vector, [i, i+1], 0)
        for vector in remainingVectors:
            if abs(np.dot(Base, vector)) != 0:
                return False
        return True

    def processLateralSystemContinuity(self, utility, moment_frame = True):
        """Process lateral system continuity, fixity, and spliced continuity lists.

        Updates the node-to-element map, determines force continuity at each node,
        assembles spliced continuity lists for column splice sizing, and optionally
        resets member fixity and enforces connection continuity for non-moment-frame
        systems (e.g. braced frames).

        Args:
            utility: Utility object providing helper methods like updateNodeToElementMap.
            moment_frame: If True, skip fixity reset and connection continuity enforcement.
        """

        def resetFixity():
            """Release all member end moments to pin-pin (simple connections)."""
            for member_ID in self.members:
                member = self.members[member_ID]
                member.releaseMoments()

        def defineForceContinuity(self):
            """Determine local force continuity at each node.

            Initializes the continuity map and delegates to each node to identify
            which members are continuous through it (e.g. spliced columns).
            """
            self.continuity = collections.defaultdict(list)
            for node_ID in self.nodes:
                node = self.nodes[node_ID]
                node.determineLocalContinuity(self, utility)

        def assembleSplicedContinuityLists():
            """Assemble spliced continuity lists for all members, not just frames.

            Merges overlapping local continuity groups into unified lists, then
            sorts each by elevation and subdivides into segments bounded by
            config.max_continuous_segments. This controls where column splices
            occur in the lateral system.
            """
            continuity_lists = []
            for node_ID in self.nodes:
                node = self.nodes[node_ID]
                if len(node.localContinuity) != 0:
                    continuity_lists.append(list(node.localContinuity))
            for cont_list in continuity_lists:
                for member in cont_list:
                    for other_cont_list in continuity_lists:
                        if member in other_cont_list and other_cont_list != cont_list:
                            other_cont_list.remove(member)
                            cont_list += other_cont_list
                            continuity_lists.remove(other_cont_list)


            self.spliced_continuity_lists = []
            max_segs = self.config.max_continuous_segments
            for cont_list in continuity_lists:
                # sort the continuity lists from the lower to the higher members (with respect to Z)
                cont_list_sorted = sorted(cont_list, key = lambda x: min(self.members[x].start_node.z, self.members[x].end_node.z))
                # Case where a single element is already modeled as continuous through the node
                if len(cont_list_sorted) == 1:
                    continue
                if (len(cont_list_sorted) / max_segs) > 1:
                    subdivisions = int(len(cont_list_sorted) / max_segs)
                    for i in range(subdivisions):
                        self.spliced_continuity_lists.append(cont_list_sorted[i*max_segs : i*max_segs + max_segs])

                else:
                    self.spliced_continuity_lists.append(cont_list_sorted)

        def enforceConnectionContinuity(self):
            """Enforce moment continuity at connections for non-moment-frame systems.

            Delegates to each node to fix member end releases where continuity
            is required (e.g. at braced frame gusset plate connections).
            """
            for node_ID in self.nodes:
                node = self.nodes[node_ID]
                node.enforceNodeContinuity(self)

        print('\tupdating continuity')
        self.currentNodeToElementMap = utility.updateNodeToElementMap(self.nodes, self.members)
        defineForceContinuity(self)
        assembleSplicedContinuityLists()
        if not moment_frame:
            resetFixity()
            enforceConnectionContinuity(self)

    def determineVolume(self):
        """Calculate total volume of all frame members (cross-sectional area times length).

        Returns:
            The total volume of all frame members.
        """
        self.V = 0.0
        for member_ID in self.frames:
            member = self.members[member_ID]
            L = member.L
            section = member.size
            member_type = member.section_type
            info = self.sec_info[member_type]
            A = info[section]['A']
            self.V += A*L
        return self.V

    def assembleVWInfoMap(self):
        """Build the section property array for virtual work displacement calculations.

        Stores the previous volume as V_old, recomputes the current volume, and
        assembles an Nx6 array (L, A, Av, Ix, Iy, J) for each frame member,
        where Ix uses the composite effective moment of inertia when applicable.
        """
        self.VW_info = []
        self.V_old = self.V
        self.determineVolume()
        for member_ID in self.frames:
            member = self.members[member_ID]
            L = member.L
            section = member.size
            member_type = member.section_type
            info = self.sec_info[member_type]
            A = info[section]['A']
            Av = info[section]['Av']
            Ix = member.composite_frame_Ix[section][0]
            Iy = info[section]['Iy']
            J = info[section]['J']
            curr_info = [L, A, Av, Ix, Iy, J]
            self.VW_info.append(curr_info)
        self.VW_info = np.array(self.VW_info)

    def computeVirtualWork(self, analysis, real, virtual):
        """Compute virtual work displacement components for a real and virtual load case pair.

        Uses the unit load method (virtual work principle) to decompose the total
        lateral displacement into axial (P), shear (V2), torsion (T), weak-axis
        bending (M2), and strong-axis bending (M3) contributions from each frame
        member. Internal forces are numerically integrated using the trapezoidal
        rule over element stations.

        Args:
            analysis: Analysis object containing virtual_forces from the structural model.
            real: Name of the real load case (e.g. an earthquake or wind combo).
            virtual: Name of the virtual (unit) load case, or a tuple for interstory mode.

        Returns:
            Tuple of (total_VW, VW_P, VW_V2, VW_T, VW_M2, VW_M3, d) where each
            VW_* is a per-member array of displacement contributions and d is the
            total displacement (sum of all member contributions).
        """
        forces_real = analysis.virtual_forces[real]
        forces_virtual = analysis.virtual_forces[virtual]
        force_map_virtual = collections.defaultdict(list)
        force_map_real = collections.defaultdict(list)


        assert (len(forces_real) == len(forces_virtual) == len(self.frames)), 'ERROR: real, virtual force and total frame array lengths are wrong: {} vs {} vs {}'.format(len(forces_real),
            len(forces_virtual), len(self.frames))

        for i in range(len(list(self.frames))):
            info = forces_virtual[i]
            label = info[0]
            p = info[1]
            v2 = info[2]
            m2 = info[3]
            m3 = info[4]
            t = info[5]
            L = info[6]
            force_map_virtual[label] = (p, v2, m2, m3, t, L)

            info = forces_real[i]
            label = info[0]
            p = info[1]
            v2 = info[2]
            m2 = info[3]
            m3 = info[4]
            t = info[5]
            L = info[6]
            force_map_real[label] = (p, v2, m2, m3, t, L)

        real_areas = []
        real_v2_values = []
        real_m2_values = []
        real_m3_values = []
        virtual_areas = []
        virtual_v2_values = []
        virtual_m2_values = []
        virtual_m3_values = []

        elmSta = self.config.elmSta
        sub = int(elmSta / 2.0)
        elmSta_divergence_v2 = []
        elmSta_divergence_m2 = []
        elmSta_divergence_m3 = []
        for member in list(self.frames):

            info = force_map_virtual[member]
            p_virt = info[0]
            t_virt = info[4]
            v2_virt = list(info[1])
            m2_virt = list(info[2])
            m3_virt = list(info[3])
            virtual_areas.append([p_virt[0], t_virt[0]])
            virtual_v2_values.append(v2_virt[:sub] + v2_virt[-sub:])
            virtual_m2_values.append(m2_virt[:sub] + m2_virt[-sub:])
            virtual_m3_values.append(m3_virt[:sub] + m3_virt[-sub:])

            info = force_map_real[member]
            p_real = list(info[0])
            t_real = list(info[4])
            v2_real = list(info[1])
            m2_real = list(info[2])
            m3_real = list(info[3])

            real_areas.append([p_real[0], t_real[0]])
            real_v2_values.append(v2_real[:sub] + v2_real[-sub:])
            real_m2_values.append(m2_real[:sub] + m2_real[-sub:])
            real_m3_values.append(m3_real[:sub] + m3_real[-sub:])
            elmSta_divergence_v2.append(len(v2_real)/2 - (elmSta-1))
            elmSta_divergence_m2.append(len(m2_real)/2 - (elmSta-1))
            elmSta_divergence_m3.append(len(m3_real)/2 - (elmSta-1))


        real_areas = np.array(real_areas)
        real_v2_values = np.array(real_v2_values)
        real_m2_values = np.array(real_m2_values)
        real_m3_values = np.array(real_m3_values)


        virtual_areas = np.array(virtual_areas)
        virtual_v2_values = np.array(virtual_v2_values)
        virtual_m2_values = np.array(virtual_m2_values)
        virtual_m3_values = np.array(virtual_m3_values)

        virtual_work = {}

        if self.config.units == 'imperial':
            E = self.config.E_imperial * self.config.tau
            G = self.config.G_imperial* self.config.tau
        else:
            E = self.config.E_metric * self.config.tau
            G = self.config.G_metric* self.config.tau


        L = self.VW_info[:, 0]
        A = self.VW_info[:, 1]
        Av = self.VW_info[:, 2]
        Ix = self.VW_info[:, 3]
        Iy = self.VW_info[:, 4]
        J = self.VW_info[:, 5]

        VW_P = real_areas[:, 0] * virtual_areas[:, 0] * L / (E*A)
        VW_T = real_areas[:, 1] * virtual_areas[:, 1] * L / (G*J)


        dx = L / (len(real_v2_values[0]) + np.array(elmSta_divergence_v2))
        aux = np.zeros_like(real_v2_values)
        aux[:, :-1] = real_v2_values[:, 1:]
        real_v2_values = (aux + real_v2_values)[:, :-1]
        aux = np.zeros_like(virtual_v2_values)
        aux[:, :-1] = virtual_v2_values[:, 1:]
        virtual_v2_values = (aux + virtual_v2_values)[:, :-1]
        VW_V2 = np.sum( (real_v2_values * virtual_v2_values) * np.expand_dims((dx) / (E*Av*4.0), 1), axis=1)


        dx = L / (len(real_m2_values[0]) + np.array(elmSta_divergence_m2))
        aux = np.zeros_like(real_m2_values)
        aux[:, :-1] = real_m2_values[:, 1:]
        real_m2_values = (aux + real_m2_values)[:, :-1]
        aux = np.zeros_like(virtual_m2_values)
        aux[:, :-1] = virtual_m2_values[:, 1:]
        virtual_m2_values = (aux + virtual_m2_values)[:, :-1]
        VW_M2 = np.sum( (real_m2_values * virtual_m2_values) * np.expand_dims((dx) / (E*Iy*4.0), 1), axis=1)

        dx = L / (len(real_m3_values[0]) + np.array(elmSta_divergence_m3))
        aux = np.zeros_like(real_m3_values)
        aux[:, :-1] = real_m3_values[:, 1:]
        real_m3_values = (aux + real_m3_values)[:, :-1]
        aux = np.zeros_like(virtual_m3_values)
        aux[:, :-1] = virtual_m3_values[:, 1:]
        virtual_m3_values = (aux + virtual_m3_values)[:, :-1]
        VW_M3 = np.sum( (real_m3_values * virtual_m3_values) * np.expand_dims((dx) / (E*Ix*4.0), 1), axis=1)

        virtual_work = VW_P + VW_V2 + VW_T + VW_M2 + VW_M3

        total_VW = list(virtual_work)
        d = np.sum(virtual_work)

        return total_VW, VW_P, VW_V2, VW_T, VW_M2, VW_M3, d

    def size(self, utility, analysis, coster, group):
        """Size structural members for strength, stiffness, composite action, and connections.

        Dispatches to the appropriate sizing routine based on the member group.
        For frames, the sizing progresses through iterations: initial max sizing,
        continuity processing, strength sizing with constraints, and finally
        combined strength-stiffness sizing using virtual work. For gravity
        systems, composite or non-composite sizing is performed. For connections,
        shear tabs and moment connections are designed at each node.

        Args:
            utility: Utility object tracking iteration state and convergence.
            analysis: Analysis object with structural analysis results.
            coster: Coster object for cost evaluation of design choices.
            group: One of 'FRAMES', 'COMPOSITE_GRAVITY', 'NONCOMPOSITE_GRAVITY',
                or 'CONNECTIONS'.
        """

        def max_strength_sizing(self):
            """Assign the largest available section to each frame member.

            Used in the first sizing iteration to ensure SAP2000/ETABS stability
            with geometric nonlinearity by starting from maximum stiffness.
            """
            print('\tassigning largest sections')
            for member_ID in self.frames:
                member = self.members[member_ID]
                if member.size != '0':
                    # NOTE: maximum sizes are better for SAP2000 stability with geometric nonlinearity
                    member.assignMaximumSize(self, self.sec_info)


        def resetFixityBeforeContinuityUpdate():
            """Fix (make rigid) all frame member end connections before continuity update."""
            print('\tfixing all connections')
            for member_ID in self.frames:
                member = self.members[member_ID]
                member.fixReleases()

        def updateMemberEffectiveLengths(self):
            """Set effective buckling lengths equal to physical member lengths (DEPRECATED).

            Assumes continuous (bucketed) moment frame segments are braced at
            each intermediate node, so effective length equals the member length.
            """
            for member in self.frames:
                self.members[member].Lx = self.members[member].Ly = self.members[member].L

        def updateMemberEffectiveLengths_old(self):
            """Compute effective buckling lengths by traversing continuous member chains (DEPRECATED, buggy).

            Recursively walks continuous member chains to accumulate total unbraced
            length for buckling checks. Contains known logic errors and is not used.
            """

            def recurse(self, member_ID, node_ID, bucket):
                """Recursively traverse continuous members from a node, accumulating them into a bucket."""
                bucket.add(member_ID)
                member = self.members[member_ID]
                node = self.nodes[node_ID]
                if (len(node.members_connected) == 2 and dimensionality == 2) or (len(node.members_connected) >=2 and dimensionality==3 and self.coplanarCheck(node,node.members_connected)):
                    if len(node.localContinuity) == 0:
                        return
                    for new_member in node.localContinuity:
                        if new_member != member_ID:
                            break

                    if self.members[new_member].start_node.ID == node_ID:
                        new_node = self.members[new_member].end_node.ID
                    else:
                        new_node = self.members[new_member].start_node.ID
                    recurse(self, new_member, new_node, bucket)

            dimensionality = self.config.dimensionality
            buckets = []
            for member_ID in self.members:
                bucket = set()
                recurse(self, member_ID, self.members[member_ID].start_node.ID, bucket)
                recurse(self, member_ID, self.members[member_ID].end_node.ID, bucket)
                if bucket not in buckets:
                    buckets.append(bucket)

            for bucket in buckets:
                if len(bucket) > 1:
                    Lx = sum(self.members[member_ID].L for member_ID in bucket)
                    for member_ID in bucket:
                        self.members[member_ID].Lx = Lx
                        if dimensionality == 3:
                            self.members[member_ID].Ly = Lx

        def apply_continuity():
            """Enforce section continuity across spliced member groups.

            For each spliced continuity list, finds the member with the largest
            cross-sectional area and assigns its section to all other frame members
            in the group that share the same section type. This models the
            practical constraint that continuous columns use a single section
            size across splice locations.
            """
            for cont_list in self.spliced_continuity_lists:
                secs = [self.members[member_ID].size for member_ID in cont_list]
                types = [self.members[member_ID].section_type for member_ID in cont_list]
                areas = [self.sec_info[types[i]][secs[i]]['A'] for i in range(len(types))]
                max_sec_id = np.argmax(areas)
                max_sec = secs[max_sec_id]
                max_sec_type = types[max_sec_id]
                #logic to be checked: only apply continuity to frames
                for member_ID in cont_list:
                    if max_sec_type == self.members[member_ID].section_type and member_ID in self.frames:
                        self.members[member_ID].size = max_sec

        def sizeForStrength(self, coster):
            """Size each frame member for strength per AISC design checks.

            Iterates over all frame members and calls their strengthSizing method,
            which evaluates demand-to-capacity ratios and builds a list of feasible
            sections for each member. Populates strength_feasible_sections (list
            of lists of available sections) and strengthDesign (selected sections).
            """
            print('\tsizing for strength')
            self.strength_feasible_sections = []
            self.strengthDesign = []
            self.currentDesign = []
            for member_ID in self.frames:
                member = self.members[member_ID]
                self.currentDesign.append(member.size)
                member.strengthSizing(self, self.config, self.sec_info, coster)



        def applySoftStoryBeamConstraint(design):
            """Ensure upper-story moment frame beams are not stiffer than lower-story beams.

            Prevents soft-story irregularity by checking each beam pair (top/bottom)
            and upsizing the lower beam if its Ix is less than the upper beam's Ix.

            Args:
                design: List of section names indexed by frame member position.

            Returns:
                The modified design list with the constraint applied.
            """
            for pair in self.beam_pairs:
                beam_top_ID, beam_bot_ID = pair[0], pair[1]
                beam_top, beam_bot = self.members[beam_top_ID], self.members[beam_bot_ID]

                ix_top, ix_bot = self.frames.index(beam_top_ID), self.frames.index(beam_bot_ID)

                sec_top, sec_bot = design[ix_top], design[ix_bot]
                Ix_top, Ix_bot = beam_top.composite_frame_Ix[sec_top][0], beam_top.composite_frame_Ix[sec_bot][0]
                if Ix_top > Ix_bot:
                    design[ix_bot] = sec_top
            return design

        def applySCWBConstraint(design):
            """Apply the Strong-Column Weak-Beam (SCWB) constraint per AISC 341.

            At each beam-column joint, ensures the column plastic section modulus
            Zx is at least 1.4 times the maximum beam Zx. If violated, the column
            is upsized to the smallest section satisfying the constraint while
            maintaining at least the same cross-sectional area.

            Args:
                design: List of section names indexed by frame member position.

            Returns:
                The modified design list with SCWB constraint applied.
            """
            for node_ID in sorted(self.nodes, key = lambda x: self.nodes[x].z, reverse = True):
                node = self.nodes[node_ID]
                beams = [member for member in node.members_connected if 'BE' in member and member in self.frames]
                cols = sorted([member for member in node.members_connected if 'CO' in member and member in self.frames], key = lambda x: self.members[x].centroid[2])
                if len(beams) == 0 or len(cols) == 0:
                    continue

                beam_secs = [design[self.frames.index(beam)] for beam in beams]
                col_bot_ID = cols[0]


                col_bot_sec = design[self.frames.index(col_bot_ID)]
                col_bot_ix = self.frames.index(col_bot_ID)
                col_bot_A = self.sec_info['W'][col_bot_sec]['A']

                beam_max_Z = max([self.sec_info['W'][sec]['Zx'] for sec in beam_secs])
                minZ = beam_max_Z * 1.4
                if self.sec_info['W'][col_bot_sec]['Zx'] < minZ:
                    for i, new_sec in enumerate(list(self.sec_info['W'].keys())):
                        Z = self.sec_info['W'][new_sec]['Zx']
                        A = self.sec_info['W'][new_sec]['A']
                        if Z >= minZ and A >= col_bot_A:
                            design[col_bot_ix] = new_sec
                            break
            return design


        def applyColumnSizeConstraint(design):
            """Ensure lower-story columns are at least as deep as upper-story columns.

            Traverses nodes from top to bottom. At each node with two columns
            (upper and lower), if the upper column depth exceeds the lower, the
            lower column section is upsized to match the upper column section.

            Args:
                design: List of section names indexed by frame member position.

            Returns:
                The modified design list with column depth constraint applied.
            """
            sorted_nodes = sorted(self.nodes, key = lambda x: self.nodes[x].z, reverse = True)
            for node_ID in sorted_nodes:
                node = self.nodes[node_ID]
                cols = sorted([member for member in node.members_connected if 'CO' in member and member in self.frames], key = lambda x: self.members[x].centroid[2])
                if len(cols) < 2:
                    continue


                col_bot_ID = cols[0]
                col_top_ID = cols[1]
                col_top, col_bot = self.members[col_top_ID], self.members[col_bot_ID]

                ix_top, ix_bot = self.frames.index(col_top_ID), self.frames.index(col_bot_ID)
                sec_top, sec_bot = design[ix_top], design[ix_bot]
                d_top, d_bot = self.sec_info[col_top.section_type][sec_top]['d'], self.sec_info[col_bot.section_type][sec_bot]['d']
                A_top, A_bot = self.sec_info[col_top.section_type][sec_top]['A'], self.sec_info[col_bot.section_type][sec_bot]['A']

                if d_top > d_bot:
                    design[ix_bot] = sec_top
            return design

        def applySidePlateConstraint(design):
            """Apply SidePlate connection geometric constraints at beam-column joints.

            Ensures the column flange width is sufficient to accommodate the beam
            flange width plus clearance requirements for SidePlate moment connections.
            Specifically checks that bcf >= bbf + 1.0 and bcf >= bbf + 1.1*tbf + 0.5.
            Also validates beam weight (max 302 plf) and depth (max 41 in) limits.
            Upsizes the column if constraints are violated.

            Args:
                design: List of section names indexed by frame member position.

            Returns:
                The modified design list with SidePlate constraints applied.
            """
            for node_ID in sorted(self.nodes, key = lambda x: self.nodes[x].z, reverse = True):
                node = self.nodes[node_ID]
                beams = [member for member in node.members_connected if 'BE' in member and member in self.frames]
                cols = sorted([member for member in node.members_connected if 'CO' in member and member in self.frames], key = lambda x: self.members[x].centroid[2])
                if len(beams) == 0 or len(cols) == 0:
                    continue

                col_bot_ID = cols[0]
                col_bot = self.members[col_bot_ID]
                col_bot_sec = design[self.frames.index(col_bot_ID)]
                col_bot_ix = self.frames.index(col_bot_ID)

                col_bot_Z = self.sec_info['W'][col_bot_sec]['Zx']
                col_bot_A = self.sec_info['W'][col_bot_sec]['A']
                col_bot_Ix = self.sec_info['W'][col_bot_sec]['Ix']
                bcf = self.sec_info['W'][col_bot_sec]['bf']

                beam_secs = [design[self.frames.index(beam)] for beam in beams]


                for b_sec in beam_secs:
                    if self.sec_info['W'][b_sec]['W'] > 302:
                        print('ERROR: beam exceeding weight of 302 plf with {}'.format(b_sec))

                    if self.sec_info['W'][b_sec]['d'] > 41.0:
                        print('ERROR: beam exceeding depth of 41 with {}'.format(b_sec))

                    bbf = self.sec_info['W'][b_sec]['bf']
                    tbf = self.sec_info['W'][b_sec]['tf']

                    if bbf + 1.0 > bcf or bbf + 1.1*tbf + 0.5 > bcf:
                        for new_sec in list(self.sec_info['W'].keys()):
                            Z = self.sec_info['W'][new_sec]['Zx']
                            A = self.sec_info['W'][new_sec]['A']
                            Ix = self.sec_info['W'][new_sec]['Ix']
                            bcf = self.sec_info['W'][new_sec]['bf']
                            if Z >= col_bot_Z and A >= col_bot_A and Ix >= col_bot_Ix and bbf + 1.0 <= bcf and bbf + 1.1*tbf + 0.5 <= bcf:
                                design[col_bot_ix] = new_sec
                                break


                    if bbf + 1.0 > bcf:
                        print('ERROR: beam-column constraint 1 exceeded by {}'.format(bbf + 1.0 - bcf))

                    if bbf + 1.1*tbf + 0.5 > bcf:
                        print('ERROR: beam-column constraint 2 exceeded by {}'.format(bbf + 1.1*tbf + 0.5 - bcf))



            return design



        def applyConstraints(design):
            """Apply all enabled design constraints to the current section design.

            Sequentially applies soft-story beam, SCWB, SidePlate, and column
            size constraints based on configuration flags.

            Args:
                design: List of section names indexed by frame member position.

            Returns:
                The modified design list with all applicable constraints applied.
            """
            if self.config.soft_story_beam_constraint:
                design = applySoftStoryBeamConstraint(design)

            if self.config.SC_WB_constraint:
                design = applySCWBConstraint(design)

            if self.config.sidePlate_constraint:
                design = applySidePlateConstraint(design)

            if self.config.column_size_constraint:
                design = applyColumnSizeConstraint(design)

            return design


        def applyDesign(design, withContinuity = False):
            """Assign a design (list of section names) to all frame members.

            Args:
                design: List of section names, one per frame member in order.
                withContinuity: If True, also enforce splice continuity after assignment.
            """
            for i in range(len(self.frames)):
                member_ID = list(self.frames)[i]
                self.members[member_ID].size = design[i]
            if withContinuity:
                apply_continuity()

        def envelopeDesign(design1, design2, criterion = 'A'):
            """Create an envelope of two designs by taking the larger section at each position.

            For each frame member, selects the section from design1 or design2 that
            has the larger value of the specified section property criterion.

            Args:
                design1: First design (list of section names).
                design2: Second design (list of section names).
                criterion: Section property key to compare (default 'A' for area,
                    also commonly 'Ix' for moment of inertia).

            Returns:
                A new design list with the envelope (maximum) section at each position.
            """
            enveloped_design = []
            for i in range(len(design1)):
                member_ID = list(self.frames)[i]
                member = self.members[member_ID]
                info = self.sec_info[member.section_type]
                sec1 = design1[i]
                sec2 = design2[i]
                if info[sec1][criterion] > info[sec2][criterion]:
                    enveloped_design.append(sec1)
                else:
                    enveloped_design.append(sec2)
            return enveloped_design

        def updateFeasibleSectionsForContinuity():
            """Filter feasible sections by intersecting feasible sets across continuous members.

            For each spliced continuity group, computes the intersection of
            strength-feasible sections so that all members in a continuous group
            share the same set of candidate sections for stiffness sizing.
            """
            for contList in self.spliced_continuity_lists:
                indeces = []
                for mem in contList:
                    if mem in self.frames:
                        indeces.append(list(self.frames).index(mem))
                if len(indeces) < 2:
                    continue
                feasible = (np.array(self.strength_feasible_sections, dtype=object))[indeces]
                feasible_filtered = [list(filter(lambda x: x in y, feasible[0])) for y in feasible[1:]][0]

                for index in indeces:
                    self.strength_feasible_sections[index] = feasible_filtered

        def assembleStiffnessBuckets(dpf_old, df_P, df_V2, df_T, df_M2, df_M3):
            """Group frame members into stiffness buckets for coordinated stiffness sizing.

            Members in the same spliced continuity list are bucketed together so
            their combined virtual work contributions and total length are used
            as a single unit when computing the stiffness index target. Members
            not in any continuity list form single-member buckets.

            Args:
                dpf_old: Per-member total virtual work displacement contributions.
                df_P: Per-member axial virtual work components.
                df_V2: Per-member shear virtual work components.
                df_T: Per-member torsion virtual work components.
                df_M2: Per-member weak-axis bending virtual work components.
                df_M3: Per-member strong-axis bending virtual work components.

            Returns:
                Dictionary mapping each member_ID to its bucket info list:
                [member_list, total_L, total_dpf, total_df_p, total_df_v2, total_df_t,
                total_df_m2, total_df_m3].
            """
            full_bucket_info = []
            bucket_map = collections.defaultdict(list)
            frame_buckets = []
            for bucket in self.spliced_continuity_lists:
                flag = True
                for ele in bucket:
                    if ele not in self.frames:
                        flag = False
                if flag and self.config.stiffness_buckets:
                    frame_buckets.append(bucket)

            for bucket in frame_buckets:
                total_L = 0
                total_dpf = 0
                total_df_p = 0
                total_df_v2 = 0
                total_df_t = 0
                total_df_m2 = 0
                total_df_m3 = 0
                for member_ID in bucket:
                    member = self.members[member_ID]
                    total_L += member.L
                    total_dpf += dpf_old[list(self.frames).index(member_ID)]
                    total_df_p += df_P[list(self.frames).index(member_ID)]
                    total_df_v2 += df_V2[list(self.frames).index(member_ID)]
                    total_df_t += df_T[list(self.frames).index(member_ID)]
                    total_df_m2 += df_M2[list(self.frames).index(member_ID)]
                    total_df_m3 += df_M3[list(self.frames).index(member_ID)]
                full_bucket_info = [bucket, total_L, total_dpf, total_df_p, total_df_v2, total_df_t, total_df_m2, total_df_m3]
                for member_ID in bucket:
                    bucket_map[member_ID] = full_bucket_info

            for member_ID in self.frames:
                if member_ID not in bucket_map:
                    member = self.members[member_ID]
                    total_L = member.L
                    total_dpf = dpf_old[list(self.frames).index(member_ID)]
                    total_df_p = df_P[list(self.frames).index(member_ID)]
                    total_df_v2 = df_V2[list(self.frames).index(member_ID)]
                    total_df_t = df_T[list(self.frames).index(member_ID)]
                    total_df_m2 = df_M2[list(self.frames).index(member_ID)]
                    total_df_m3 = df_M3[list(self.frames).index(member_ID)]
                    bucket_map[member_ID] = [[member_ID], total_L, total_dpf, total_df_p, total_df_v2, total_df_t, total_df_m2, total_df_m3]

            return bucket_map

        def findOptimalStiffnessSizes(bucket_map, DPF_old, DF_P, DF_V, DF_T, DF_M2, DF_M3, target_si, utility):
            """Find the optimal section for each frame member to meet the target stiffness index.

            For each member, iterates over its strength-feasible sections and
            predicts the new virtual work displacement using property ratios
            (old/new for Ix, Iy, A, J, Av). Selects the section whose stiffness
            index (displacement per unit volume) is closest to the target while
            respecting the bump_limit (maximum area increase) and depth constraint.

            Args:
                bucket_map: Stiffness bucket info from assembleStiffnessBuckets.
                DPF_old: Per-member total virtual work displacement contributions.
                DF_P: Per-member axial virtual work components.
                DF_V: Per-member shear virtual work components.
                DF_T: Per-member torsion virtual work components.
                DF_M2: Per-member weak-axis bending virtual work components.
                DF_M3: Per-member strong-axis bending virtual work components.
                target_si: Target stiffness index (target displacement / total volume).
                utility: Utility object (unused but passed for interface consistency).

            Returns:
                Tuple of (A_new, criterions) where A_new is a list of optimal section
                names and criterions is the corresponding list of Ix values.
            """
            a = self.VW_info[:, 1]
            L = self.VW_info[:, 0]
            A = np.zeros_like(DPF_old)
            A_new = []
            criterions = []
            A[:] = a
            for j in range(len(self.frames)):
                member_ID = list(self.frames)[j]
                member = self.members[member_ID]
                sec_old = member.size
                info = self.sec_info[member.section_type]

                l = bucket_map[member_ID][1]

                a_old = self.VW_info[j, 1]
                av_old = self.VW_info[j, 2]
                Ix_old = self.VW_info[j, 3]
                Iy_old = self.VW_info[j, 4]
                J_old = self.VW_info[j, 5]

                dpf_old = bucket_map[member_ID][2]
                df_p = bucket_map[member_ID][3]
                df_v = bucket_map[member_ID][4]
                df_t = bucket_map[member_ID][5]
                df_m2 = bucket_map[member_ID][6]
                df_m3 = bucket_map[member_ID][7]

                best_sec = (self.strength_feasible_sections[j][0], -1, 0)
                sections = np.array(self.strength_feasible_sections[j])
                for sec in sections:
                    d_new = info[sec]['d']
                    if d_new > self.config.max_frame_depth:
                        continue
                    a_new = info[sec]['A']
                    Ix_new = member.composite_frame_Ix[sec][0]
                    Iy_new = info[sec]['Iy']
                    J_new = info[sec]['J']
                    av_new = info[sec]['Av']
                    dpf_new = df_m3*Ix_old/Ix_new + df_m2*Iy_old/Iy_new + df_p*a_old/a_new + df_t*J_old/J_new + df_v*av_old/av_new
                    new_si = dpf_new/(a_new*l)

                    if abs(target_si - new_si) < abs(target_si - best_sec[1]) and a_new/a_old <= self.config.bump_limit and target_si/new_si >= 0.0:
                        best_sec = (sec, new_si, Ix_new)

                A_new.append(best_sec[0])
                criterions.append(best_sec[-1])
            return A_new, criterions

        def sizeForStiffness(self, analysis, utility):
            """Size frame members for lateral stiffness using virtual work optimization.

            For each governing drift combo, computes virtual work displacement
            decomposition, determines a target stiffness index from the allowable
            drift, and selects optimal sections. When multiple combos govern,
            envelopes the designs by taking the stiffest section at each position.
            """
            print('\tsizing for stiffness')
            self.assembleVWInfoMap()
            updateFeasibleSectionsForContinuity()


            stiffness_designs = []
            envelope_criterion = []
            for governing_combo in analysis.governing_combos:
                real_case = governing_combo[1]
                drift = governing_combo[7]

                if self.config.sizing_mode == 'interstory':
                    name = '{}_{}_{}'.format(governing_combo[0][0], governing_combo[0][1], governing_combo[1])
                    virtual_case = ('{}_{}'.format(governing_combo[0][0], governing_combo[1]), '{}_{}'.format(governing_combo[0][1], governing_combo[1]))
                else:
                    virtual_case = name = '{}_{}'.format(governing_combo[0], governing_combo[1])

                target_drift = float(np.around(governing_combo[6]*10.0, 0)/10.0)
                if real_case in analysis.RS_combos or real_case in analysis.ELF_combos:
                    target_drift *= self.config.If/self.config.Cd #to remove scaling factors
                    drift *= self.config.If/self.config.Cd #to remove scaling factors
                target_SI = target_drift/(np.around(self.V, 0))


                if self.config.sizing_mode == 'interstory':
                    DPF_old_t, DF_P_t, DF_V2_t, DF_T_t, DF_M2_t, DF_M3_t, d_t  = self.computeVirtualWork(analysis, real_case, virtual_case[0]) # top
                    DPF_old_b, DF_P_b, DF_V2_b, DF_T_b, DF_M2_b, DF_M3_b, d_b  = self.computeVirtualWork(analysis, real_case, virtual_case[1]) # bot
                    DPF_old, d = list(np.array(DPF_old_t) - np.array(DPF_old_b)), d_t - d_b
                    DF_M2, DF_M3 = list(np.array(DF_M2_t) - np.array(DF_M2_b)), list(np.array(DF_M3_t) - np.array(DF_M3_b))
                    DF_P = list(np.array(DF_P_t) - np.array(DF_P_b))
                    DF_V2 = list(np.array(DF_V2_t) - np.array(DF_V2_b))
                    DF_T = list(np.array(DF_T_t) - np.array(DF_T_b))
                else:
                    DPF_old, DF_P, DF_V2, DF_T, DF_M2, DF_M3, d  = self.computeVirtualWork(analysis, real_case, virtual_case)

                if self.config.print_VW_info:
                    print('\tcombo: {0} \tobserved drift: {1:3.2f} \tcomputed drift: {2:3.2f}'.format(name, drift, d))
                else:
                    assert abs(d - drift) <= 0.2*d, 'ERROR: drift computed with virtual work significantly differs from real drift for {}'.format(virtual_case)
                bucket_map = assembleStiffnessBuckets(DPF_old, DF_P, DF_V2, DF_T, DF_M2, DF_M3)
                design, criterion = findOptimalStiffnessSizes(bucket_map, DPF_old, DF_P, DF_V2, DF_T, DF_M2, DF_M3, target_SI, utility)
                stiffness_designs.append(np.array(design))
                envelope_criterion.append(criterion)

            ixs = np.argmax(envelope_criterion, axis = 0)
            self.stiffnessDesign = [design[ixs[i]] for i, design in enumerate(np.transpose(np.array(stiffness_designs)))]


        def sizeCompositeBeams(self, analysis, coster):
            """Size composite steel-concrete floor beams and girders for strength and deflection.

            Processes filler beams first, then girders (which depend on filler beam
            depths for construction clearance). Each composite member selects the
            optimal section, stud count, and degree of composite action to minimize
            cost while satisfying strength and serviceability requirements.
            """
            compositeMap = collections.defaultdict(tuple)

            for member_ID in self.filler_beams:
                if member_ID in self.composites:
                    assert 'BE' in member_ID, 'ERROR: Composite element must be a beam!'
                    self.members[member_ID].optimalCompositeSizing(self.sec_info['W'], self.config, coster, compositeMap)
            for member_ID in self.girders:
                if member_ID in self.composites:
                    assert 'BE' in member_ID, 'ERROR: Composite element must be a beam.'
                    offspring_d = [self.sec_info['W'][self.members[ele].size]['d'] for ele in self.girderOffspringBeams[member_ID]]
                    self.members[member_ID].optimalCompositeSizing(self.sec_info['W'], self.config, coster, compositeMap, offspring_d)

        def sizeNonCompositeElements(self, coster):
            """Find the optimal non-composite design for gravity system elements.

            Unlike the frame strength sizing (which populates a design list for
            later application), this function directly assigns the optimal section
            to each non-composite member during iteration.
            """
            self.strengthDesign = [] #not used
            self.strength_feasible_sections = [] #not used
            for member_ID in self.noncomposites:
                self.members[member_ID].optimalNonCompositeSizing(self.sec_info, self.config, coster)


        def updateFrameCosts(self, utility, coster):
            """Update cost estimates for all frame members after stiffness convergence or final envelope."""
            for member_ID in self.frames:
                member = self.members[member_ID]
                member.updateFrameMemberCost(utility, self.config, coster)

        def sizeConnections(self, analysis, coster):
            """Design shear tab and moment connections at every node.

            Determines connection geometry at each node, then sizes optimal
            connections (bolt patterns, plate thicknesses, welds) while tracking
            any design failures.
            """
            self.connection_failures = collections.defaultdict(int)
            for node in self.nodes:
                self.nodes[node].determineConnectionGeometry(self, analysis)
                self.connection_failures = self.nodes[node].optimalConnectionSizing(self, analysis, self.connection_failures, coster)


        print('SIZING - ', group, '-', utility.sizing_iteration)
        warnings.filterwarnings("error")

        assert group in ['FRAMES', 'COMPOSITE_GRAVITY', 'NONCOMPOSITE_GRAVITY', 'CONNECTIONS'], 'Error: {} group does not exist!'.format(group)

        if group == 'COMPOSITE_GRAVITY':
            # Size for composite beam/girder strength and vertical floor deflections
            sizeCompositeBeams(self, analysis, coster)

        elif group == 'NONCOMPOSITE_GRAVITY':
            sizeNonCompositeElements(self, coster)
            utility.saveCheckpoint(self, coster, analysis, self.config, label = 'gravity', cost_info = False)

        elif group == 'FRAMES':
            if abs(analysis.frequency) <= 0.01 and utility.sizing_iteration > 0:
                utility.sizing_converged = True

            if utility.sizing_iteration == 0:
                max_strength_sizing(self)
                if self.config.reset_fixity:
                    resetFixityBeforeContinuityUpdate()
            elif utility.sizing_iteration == 1:
                self.processLateralSystemContinuity(utility, moment_frame = self.config.moment_frame)
            elif utility.sizing_iteration == 2:
                sizeForStrength(self, coster)
                applyDesign(applyConstraints(self.strengthDesign), withContinuity = True)
            elif utility.sizing_iteration > 2:
                utility.sizing_converged = True
                sizeForStrength(self, coster)
                if len(analysis.governing_combos) != 0 and self.config.size_for_stiffness:
                    utility.sizing_converged = False
                    sizeForStiffness(self, analysis, utility)
                    # continuity is controlled with the self.config.max_continuous_segments parameter ONLY).
                    if self.config.stiffness_design_envelope:
                        applyDesign(envelopeDesign(self.currentDesign, applyConstraints(self.stiffnessDesign), 'Ix'), withContinuity = True)
                    else:
                        applyDesign(applyConstraints(self.stiffnessDesign), withContinuity = True)

                updateFrameCosts(self, utility, coster)

            elif utility.sizing_iteration == 3 and len(analysis.governing_combos) == 0:
                print('\tLast strength sizing envelope, no stiffness design required')
                applyDesign(applyConstraints(self.strengthDesign), withContinuity = True)
                updateFrameCosts(self, utility, coster)

        elif group == 'CONNECTIONS':
            sizeConnections(self, analysis, coster)



    def optimize(self, utility, analysis):
        """Run topology optimization by ranking, removing, and stabilizing members.

        Performs one iteration of the topology optimization loop. First checks for
        convergence (mechanism formation or cost stagnation). If not converged,
        computes each member's stiffness contribution via virtual work, ranks
        members by their cost-to-contribution ratio (fully stressed / virtual work
        ratio), removes the lowest-value members, then adds members back as needed
        to prevent kinematic mechanisms. Finally, deletes removed members from the
        analysis model and saves a checkpoint.

        Args:
            utility: Utility object tracking iteration count and convergence state.
            analysis: Analysis object with structural model interface and analysis results.
        """

        def memberStiffnessContribution(self, analysis):
            """Compute each member's stiffness contribution across all topology load combos.

            For each topology combo, computes per-member virtual work displacement
            fractions normalized by the total displacement, then scales by the
            combo's importance factor. Returns either the average or maximum
            contribution across combos (per config.vw_contribution_type).

            Args:
                analysis: Analysis object with topology_combos and virtual forces.

            Returns:
                List of stiffness contribution values, one per member.
            """
            topology_combos = analysis.topology_combos
            print('\trelevant combos: ', len(topology_combos))
            self.assembleVWInfoMap()
            all_contributions = np.zeros((len(self.members),len(topology_combos)))
            factors = np.zeros((len(topology_combos)))

            for i in range(len(topology_combos)):
                case = topology_combos[i]
                real= case[1]
                virtual = case[0] + '_' + case[1]
                factors[i] = case[2]
                all_contributions[:,i] = self.computeVirtualWork(analysis, real, virtual)[0]

            sum_vector = np.sum(all_contributions, axis=0)
            all_contributions = (all_contributions/sum_vector) * factors
            max_contributions = np.max(all_contributions, axis=1)
            average_contributions = np.mean(np.abs(all_contributions), axis=1)

            if self.config.vw_contribution_type == 'average':
                contribution = list(average_contributions)
            else:
                contribution = list(max_contributions)

            for i in range(len(contribution)):
                member_ID = list(self.members)[i]
                self.members[member_ID].vw = contribution[i]
            return contribution

        def rankAndRemoveMembers(self, contribution, utility):
            """Rank members by cost-to-stiffness ratio and select members for removal.

            Computes the fully-stressed value (FV) for each member as
            cost^fv_exp / contribution. Members with zero force are automatically
            removed. Remaining members are sorted by descending FV and the
            highest-FV (least efficient) members are selected for removal up to
            the backFill target, with ties included.

            Args:
                contribution: List of stiffness contribution values per member.
                utility: Utility object (used for interface consistency).
            """
            FV = []
            zeroForce = []
            for i in range(len(self.members)):
                member_ID = list(self.members)[i]
                member = self.members[member_ID]
                if float(contribution[i]) == 0.0:
                    fv = float('inf')
                else:
                    fv = member.cost**self.config.fv_exp / contribution[i]
                member.fv = fv
                FV.append([fv,member_ID])
                if member.strengthCombo == 'ZERO_FORCE' and member_ID not in self.nonRemovable:
                    zeroForce.append(member_ID)

            sorted_FV = sorted(FV, reverse=True)
            sorted_members = [sorted_FV[i][1] for i in range(len(FV))]
            FV = [sorted_FV[i][0] for i in range(len(FV))]
            membersRemoved = zeroForce
            membersRemaining = sorted_members
            for ele in self.nonRemovable:
                membersRemaining.remove(ele)

            print('\tzero force count:', len(zeroForce))
            for ele in membersRemoved:
                membersRemaining.remove(ele)

            if len(zeroForce) < self.backFill:
                removal = min(len(membersRemaining),self.backFill - len(zeroForce))
                bottomElement = membersRemaining[removal-1]
                threshold_fv = float(np.around(self.members[bottomElement].fv,0))
                threshold_cost = float(np.floor(self.members[bottomElement].cost))
                for element in membersRemaining[removal:]:
                    if float(np.floor(self.members[element].cost)) == threshold_cost and np.abs(float(np.around(self.members[element].fv,0)) - threshold_fv) <= 0.05*threshold_fv:
                        removal += 1

                membersRemoved += membersRemaining[:removal]
                membersRemaining = membersRemaining[removal:]

            self.membersRemaining = membersRemaining + self.nonRemovable
            self.membersRemoved = membersRemoved

        def addBackMembersAtLoadedNodes(self, nodesToCheck, nodeToElementRemainingMap, nodeToElementRemovedMap):
            """Restore removed members at critical (loaded) nodes to maintain minimum connectivity.

            At each critical node, if the number of remaining connected members is
            below the configured minimum, adds back removed members until the
            minimum is met or no more removed members are available.

            Args:
                nodesToCheck: Mutable set of node IDs requiring stability verification.
                nodeToElementRemainingMap: Dict mapping node IDs to lists of remaining member IDs.
                nodeToElementRemovedMap: Dict mapping node IDs to lists of removed member IDs.
            """
            for node_ID in self.criticalNodes:
                if node_ID in nodesToCheck:
                    numberToAddBack = max(0,self.config.min_elements_at_loaded_nodes - len(nodeToElementRemainingMap[node_ID]))
                    for member_ID in nodeToElementRemovedMap[node_ID]:
                        if numberToAddBack > 0:
                            start_node = self.members[member_ID].start_node.ID
                            end_node = self.members[member_ID].end_node.ID
                            nodeToElementRemovedMap[start_node].remove(member_ID)
                            nodeToElementRemovedMap[end_node].remove(member_ID)
                            nodeToElementRemainingMap[start_node].append(member_ID)
                            nodeToElementRemainingMap[end_node].append(member_ID)
                            nodesToCheck.add(start_node)
                            nodesToCheck.add(end_node)
                            self.membersRemaining.append(member_ID)
                            self.membersRemoved.remove(member_ID)
                            numberToAddBack -= 1
                        else:
                            break

        def isNodeStable(self, node, nodeToElementRemainingMap, elementGroup = None):
            """Determine whether a node remains kinematically stable after member removal.

            A node is stable if it is a ground node with at least one connection,
            has two collinear members (continuous pass-through), or in 3D has
            non-coplanar connections. In 2D, a minimum member count is enforced.
            Critical (loaded) nodes require a higher minimum connectivity.

            Args:
                node: The Node object to check.
                nodeToElementRemainingMap: Dict mapping node IDs to remaining member IDs.
                elementGroup: Optional override for the member list at this node.

            Returns:
                True if the node is kinematically stable.
            """
            if elementGroup is None:
                elementGroup = nodeToElementRemainingMap[node.ID]

            if node.ID in self.criticalNodes and len(elementGroup) < self.config.min_elements_at_loaded_nodes:
                return False
            if len(elementGroup) == 0:
                return True
            if node.ID in self.groundNodes and len(elementGroup) >= 1:
                return True
            if len(elementGroup) == 2 and self.collinearCheck(elementGroup[0], elementGroup[1]):
                return True
            if self.config.dimensionality == 3:
                if self.coplanarCheck(node,elementGroup):
                    for element_ID in elementGroup:
                        member = self.members[element_ID]
                        node2 = member.start_node
                        if node2.ID == node.ID:
                            node2 = member.end_node
                        if not self.coplanarCheck(node2, nodeToElementRemainingMap[node2]) and len(elementGroup) > 1:
                            return True
                    return False
                else:
                    return True
            if self.config.dimensionality == 2:
                if len(elementGroup) < self.config.min_elements_at_nodes_2D:
                    return False
            return True

        def addBestElementBack(self, node, nodeToElementRemainingMap, nodeToElementRemovedMap, nodesToCheck):
            """Restore the lowest-FV (most efficient) removed member to stabilize an unstable node.

            Searches removed members at the node, ordered by ascending FV ratio,
            and adds back the first candidate that would make the node stable.
            Updates all tracking structures (remaining/removed lists, maps, nodesToCheck).

            Args:
                node: The unstable Node object.
                nodeToElementRemainingMap: Dict mapping node IDs to remaining member IDs.
                nodeToElementRemovedMap: Dict mapping node IDs to removed member IDs.
                nodesToCheck: Mutable set of node IDs requiring stability verification.
            """
            node_ID = node.ID
            candidates = nodeToElementRemovedMap[node_ID]
            ordered_idxs = np.argsort(np.array([self.members[candidate_ID].fv for candidate_ID in candidates]))
            best_candidate = None
            for i in range(len(ordered_idxs)):
                candidate_ID = candidates[i]
                potentialGroup = nodeToElementRemainingMap[node_ID] + [candidate_ID]
                if isNodeStable(self, node, nodeToElementRemovedMap, potentialGroup):
                    best_candidate = candidate_ID
                    break

            if best_candidate is None:
                print('\tcould not stabilize node',node_ID)
                nodesToCheck.remove(node_ID)
            else:
                start_node = self.members[best_candidate].start_node.ID
                end_node = self.members[best_candidate].end_node.ID

                self.membersRemoved.remove(best_candidate)
                self.membersRemaining.append(best_candidate)
                nodesToCheck.add(start_node)
                nodesToCheck.add(end_node)
                nodeToElementRemovedMap[start_node].remove(best_candidate)
                nodeToElementRemovedMap[end_node].remove(best_candidate)
                nodeToElementRemainingMap[start_node].append(best_candidate)
                nodeToElementRemainingMap[end_node].append(best_candidate)

        def additionalNodeCleanUp(self):
            """Remove remaining members at nodes where all members are underutilized.

            Identifies nodes where every connected member is removable (not in
            nonRemovable) and the average demand-to-capacity ratio or virtual work
            contribution is below configured thresholds. Removes all such members
            to clean up low-utilization clusters in the topology.
            """
            for node_ID in self.nodes:
                node = self.nodes[node_ID]
                members_connected = node.members_connected
                feasible = True
                extra_removals = []
                for member_ID in members_connected:
                    if member_ID in self.nonRemovable:
                        feasible = False
                        break
                    if member_ID not in self.membersRemoved:
                        extra_removals.append(member_ID)

                if feasible and len(extra_removals) != 0:
                    mean_dc = np.mean([self.members[member_ID].strengthRatio for member_ID in extra_removals])
                    mean_vw = np.mean([self.members[member_ID].vw for member_ID in extra_removals])
                    if mean_dc <= self.config.dc_limit or mean_vw <= self.config.vw_limit:
                        print('\tadditional cleanup',node_ID)
                        for member_ID in extra_removals:
                            self.membersRemoved.append(member_ID)
                            self.membersRemaining.remove(member_ID)

        def preventMechanisms(self, requiredRemoval):
            """Ensure the structure remains kinematically stable after member removal.

            First performs additional node cleanup, then iterates over all nodes
            affected by removals. At each unstable node, adds back the most
            efficient removed member until stability is restored. If fewer members
            could be removed than required, increases the backFill count for the
            next ranking pass.

            Args:
                requiredRemoval: Target number of members to remove this iteration.
            """
            additionalNodeCleanUp(self)

            nodesToCheck = set()
            for member_ID in self.membersRemoved:
                nodesToCheck.add(self.members[member_ID].start_node.ID)
                nodesToCheck.add(self.members[member_ID].end_node.ID)

            nodeToElementRemainingMap = collections.defaultdict(list)
            nodeToElementRemovedMap = collections.defaultdict(list)
            for node_ID in self.currentNodeToElementMap:
                for member_ID in self.currentNodeToElementMap[node_ID]:
                    if member_ID in self.membersRemaining:
                        nodeToElementRemainingMap[node_ID].append(member_ID)
                    else:
                        nodeToElementRemovedMap[node_ID].append(member_ID)

            addBackMembersAtLoadedNodes(self, nodesToCheck, nodeToElementRemainingMap, nodeToElementRemovedMap)
            initiallyUnstableNodes = [node_ID for node_ID in self.nodes if not isNodeStable(self, self.nodes[node_ID], self.currentNodeToElementMap)]
            while len(nodesToCheck) != 0:
                nodeList = list(nodesToCheck)
                for node_ID in nodeList:
                    node = self.nodes[node_ID]
                    if isNodeStable(self,node,nodeToElementRemainingMap) or node_ID in initiallyUnstableNodes:
                        nodesToCheck.remove(node_ID)
                    else:
                        addBestElementBack(self, node, nodeToElementRemainingMap, nodeToElementRemovedMap, nodesToCheck)


            print ('\tpossible to remove:',len(self.membersRemoved))
            print ('\trequired to remove:', requiredRemoval)
            print ('\tlength of members remaining:', len(self.membersRemaining))

            if len(self.membersRemoved) < requiredRemoval:
                self.backFill +=  requiredRemoval - len(self.membersRemoved)
                print ('\t---- BACKFILL: ---- ', self.backFill)
            else:
                self.backFill = 0

        def finalizeOutputs(self, analysis, utility):
            """Delete removed members from the analysis model and save the file.

            Unlocks the SAP2000/ETABS model, deletes all removed frame objects,
            saves the model file, and increments the topology iteration counter.
            """
            analysis.SM.SetModelIsLocked(False)
            for member_ID in self.membersRemoved:
                del self.members[member_ID]
                analysis.SM.FrameObj.Delete(member_ID)
                analysis.primary.remove(member_ID)
            analysis.SM.File.Save(analysis.path)
            utility.topology_iteration += 1
            print('\n')

        def stabilityCheck(self, analysis, utility):
            """Check if the structure has become a mechanism (near-zero fundamental frequency).

            If the first modal frequency is near zero or the sizing was infeasible,
            marks topology as converged since further member removal would be
            counterproductive.
            """
            if abs(analysis.frequency) <= 0.01 or not utility.sizing_feasible:
                utility.topology_converged = True
                print('\tCONVERGED: generated a mechanism')

        def costIncreaseCheck(self, utility):
            """Check if the optimization has stagnated (cost not improving for N iterations).

            Compares the current iteration against the iteration of the minimum
            cost observed. If the gap exceeds config.iterations_without_improvement,
            marks topology as converged.
            """
            minCost = np.min(self.costHistory)
            minIteration = np.argmin(self.costHistory)
            if minIteration > utility.topology_iteration + self.config.iterations_without_improvement:
                utility.topology_converged = True
                print('\tCONVERGED: exceeded number of iterations without improval')


        print('OPTIMIZING')
        warnings.filterwarnings("error")
        stabilityCheck(self, analysis, utility)
        costIncreaseCheck(self, utility)
        if not utility.topology_converged:
            average_contribution = memberStiffnessContribution(self, analysis)
            requiredRemoval = min(len(self.members) - len(self.nonRemovable), int(np.ceil(len(self.members)*self.config.removal_rate)))
            self.backFill = requiredRemoval
            while self.backFill != 0:
                rankAndRemoveMembers(self, average_contribution, utility)
                preventMechanisms(self, requiredRemoval)

            finalizeOutputs(self, analysis, utility)
            utility.saveCheckpoint(self, analysis, self.config, label = 'topology', cost_info = True)
        else:
            print('\tFind optimal structure model in checkpoint folder #', np.argmin(self.costHistory))
            print('\tOptimal cost: $', min(self.costHistory))
