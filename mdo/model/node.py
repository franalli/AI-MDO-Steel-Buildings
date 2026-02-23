import collections
import numpy as np
from scipy.optimize import minimize_scalar

class Node:
    """Represents a structural node (joint) in a steel building model.

    A node stores its spatial coordinates, restraint conditions, and connectivity
    to structural members. It is responsible for determining local continuity,
    classifying connection geometry, and designing steel connections (shear tabs,
    RBS moment connections) at the joint according to AISC provisions.

    Attributes:
        ID: Unique node identifier.
        x, y, z: Global coordinates of the node.
        U1, U2, U3: Translational restraint flags.
        R1, R2, R3: Rotational restraint flags.
        members_connected: List of member IDs that pass through this node.
        localContinuity: Member pair (or single member) that is continuous through this node.
        connection_cost: Computed connection cost at this node (deprecated workflow).
        geometry: Dictionary describing the connection geometry type and attached members.
        optimalConnectionDesign: Dict mapping connection keys to optimal design solutions and costs.
    """

    def __init__(self, node_ID, X, Y, Z, U1, U2, U3, R1, R2, R3):
        """Initialize a node with coordinates and restraint conditions.

        Args:
            node_ID: Unique identifier for this node.
            X: Global X coordinate.
            Y: Global Y coordinate.
            Z: Global Z coordinate.
            U1: Translational restraint in the 1-direction.
            U2: Translational restraint in the 2-direction.
            U3: Translational restraint in the 3-direction.
            R1: Rotational restraint about the 1-axis.
            R2: Rotational restraint about the 2-axis.
            R3: Rotational restraint about the 3-axis.
        """
        self.ID = node_ID
        self.x = X
        self.y = Y
        self.z = Z
        self.U1 = U1
        self.U2 = U2
        self.U3 = U3
        self.R1 = R1
        self.R2 = R2
        self.R3 = R3
        self.members_connected = None
        self.localContinuity = None
        self.connection_cost = None
        self.geometry = None
        self.optimalConnectionDesign = collections.defaultdict(list)

    def isThrough(self, member, utility):
        """Check if this node lies along (is 'through') a given member.

        A node is considered 'through' a member if it lies exactly on the line
        segment between the member's start and end nodes, verified by checking
        that dist(start, self) + dist(self, end) == dist(start, end). Also
        requires the member to have a nonzero size assignment.

        Args:
            member: The member object to test against.
            utility: Utility object providing the distance calculation method.

        Returns:
            True if this node lies on the member and the member has a valid size.
        """
        x1, y1, z1 = member.start_node.x, member.start_node.y, member.start_node.z
        x2, y2, z2 = self.x, self.y, self.z
        x3, y3, z3 = member.end_node.x, member.end_node.y, member.end_node.z
        return utility.distance(x1, y1, z1, x2, y2, z2) + utility.distance(x2, y2, z2, x3, y3, z3) == utility.distance(x1, y1, z1, x3, y3, z3) and member.size != '0'

    def findCurrentMembersConnected(self, utility, members):
        """Find all members that pass through this node.

        Iterates over all members in the model and uses isThrough to identify
        those whose geometry passes through this node's coordinates.

        Args:
            utility: Utility object providing distance calculations.
            members: Dictionary of member_ID -> member objects.

        Returns:
            List of member IDs connected at this node.
        """
        self.members_connected = []
        for member_ID in members:
            member = members[member_ID]
            if self.isThrough(member, utility):
                self.members_connected.append(member_ID)
        return self.members_connected


    def determineLocalContinuity(self, structure, utility):
        """Determine which member pair is continuous through this node.

        Identifies the pair of collinear members that should be treated as
        continuous at this joint. First checks whether any single member already
        spans through the node (i.e., the node is interior to the member). If
        not, it examines all pairs of attached members sharing the same unit
        vector. When multiple collinear pairs exist, continuity is resolved by
        either a hierarchy rule (columns > beams > braces) or a force-based
        rule (highest combined axial force governs), controlled by the config
        setting ``continuity_rule``. The result is stored in
        ``self.localContinuity`` and registered in ``structure.continuity``.

        Args:
            structure: Structure object containing members, config, and continuity map.
            utility: Utility object providing distance calculations.
        """
        attached_members = structure.currentNodeToElementMap[self.ID]
        self.localContinuity = []

        for member_ID in attached_members:
            member = structure.members[member_ID]
            if self.isThrough(member, utility) and member.start_node.ID != self.ID and member.end_node.ID != self.ID:
                self.localContinuity.append(member_ID)
                return
        pairs = []
        for member_ID_1 in attached_members:
            member1 = structure.members[member_ID_1]
            for member_ID_2 in attached_members:
                member2 = structure.members[member_ID_2]
                if member_ID_1 != member_ID_2 and list(member1.unitVector) == list(member2.unitVector):
                    axialForce = np.abs(member1.maxP) + np.abs(member2.maxP)
                    pairs.append([member_ID_1, member_ID_2, axialForce])

        if len(pairs) > 1:
            # Hierarchy-based logic
            if structure.config.continuity_rule == 'H':
                column_pairs = []
                beam_pairs = []
                brace_pairs = []
                for pair in pairs:
                    ele1 = pair[0]
                    ele2 = pair[1]
                    if pair[0][:2] == 'CO':
                        column_pairs.append(pair)
                    elif pair[0][:2] == 'BE':
                        beam_pairs.append(pair)
                    else:
                        brace_pairs.append(pair)
                if len(column_pairs) == 0:
                    if len(beam_pairs) == 0:
                        if len(brace_pairs) != 0:
                            brace_pairs = sorted(brace_pairs, key=lambda x: x[2], reverse = True)
                            self.localContinuity = brace_pairs[0][:2]
                    else:
                        self.localContinuity = beam_pairs[0][:2]

                else:
                    self.localContinuity = column_pairs[0][:2]

            # Force-Based Continuity Logic
            else:
                pairs = sorted(pairs, key=lambda x: x[2], reverse = True)
                self.localContinuity = pairs[0][:2]
        elif len(pairs) == 1:
            self.localContinuity = pairs[:2]
        if len(self.localContinuity) > 0 :
            structure.continuity[self.localContinuity[0]].append(self.localContinuity[1])
            structure.continuity[self.localContinuity[1]].append(self.localContinuity[0])

    def enforceNodeContinuity(self, structure):
        """Set moment release flags on members to enforce continuity at this node.

        For the continuous member pair identified by determineLocalContinuity,
        this method sets the moment release flags (M2I/M2J/M3I/M3J) to False
        at the shared node end, preventing moment releases at continuous joints.
        The correct end (I or J) is determined by matching the start/end node IDs
        of the two continuous members. If no continuous pair exists but members
        are connected, a single member's release flag at this node is cleared.

        Args:
            structure: Structure object containing the members dictionary.
        """
        members = structure.members
        if len(self.localContinuity) > 0:
            member1 = members[self.localContinuity[0]]
            member2 = members[self.localContinuity[1]]
            if member1.start_node.ID == member2.start_node.ID:
                member1.M2I = member1.M3I = member2.M2I = member2.M3I = False
            elif member1.start_node.ID == member2.end_node.ID:
                member1.M2I = member1.M3I = member2.M2J = member2.M3J = False
            elif member1.end_node.ID == member2.start_node.ID:
                member1.M2J = member1.M3J = member2.M2I = member2.M3I = False
            elif member1.end_node.ID == member2.end_node.ID:
                member1.M2J = member1.M3J = member2.M2J = member2.M3J = False
        elif len(self.localContinuity) == 0 and len(self.members_connected) > 0:
            random_member = members[self.members_connected[0]]
            if random_member.start_node.ID == self.ID:
                random_member.M2I = random_member.M3I = False
            else:
                random_member.M2J = random_member.M3J = False

    def computeConnectionCost(self, structure):
        """Compute the connection cost at this node based on connected member weights.

        DEPRECATED. Uses a simplified cost model with fixed cost (C0), weight-based
        cost (Cw), and a multiplier per connected member (Cm). The result is stored
        in ``self.connection_cost``.

        Args:
            structure: Structure object containing config parameters and members.
        """
        c0 = structure.config.C0
        cw = structure.config.Cw
        cm = structure.config.Cm
        num_elements = len(self.members_connected)
        memberWeightCost = 0
        for member_ID in self.members_connected:
            memberWeightCost += structure.members[member_ID].weightCost
        self.connection_cost = c0 + memberWeightCost * (cw + cm*num_elements)

    def determineConnectionGeometry(self, structure, analysis):
        """Classify the connection geometry type based on attached members and orientations.

        Categorizes the joint into one of several connection geometry types:
        - 'baseplate': node is at the base elevation with a single column.
        - 'shear_tab_beams': beam-to-girder connections with no columns present.
        - 'shear_tab_RBS_col': beam-to-column connections, distinguishing between
          flange-to-flange (FF), flange-to-web (FW), and RBS moment frame beams.

        The flange-to-flange vs flange-to-web classification is determined by
        comparing each beam's unit vector against the column web direction
        (obtained from the analysis model's local axes). Beams parallel to the
        column web connect to the flanges; beams perpendicular connect to the web.

        The result is stored in ``self.geometry`` as a dictionary with a 'type'
        key and member groupings.

        Args:
            structure: Structure object containing members, nodes, and frame/girder lists.
            analysis: Analysis object providing access to the SAP/ETABS model for
                retrieving column local axis orientations.
        """
        members = structure.members
        nodes = structure.nodes

        elements = self.members_connected

        columns = sorted([ele for ele in elements if 'CO' in ele], key = lambda x: members[x].centroid[2])
        beams = [ele for ele in elements if 'BE' in ele]
        assert len(columns) + len(beams) == len(elements), 'ERROR: unknown connection geometry'

        if len(elements) <= 1:
            geometry = None
        elif self.z == structure.minZ:
            geometry = {'type':'baseplate', 'members':elements}
        elif len(columns) == 0:
            beam_vecs = np.array([members[beam].unitVector for beam in beams])
            girders = [beam for beam in beams if beam in structure.girders]
            beams = [beam for beam in beams if beam not in structure.girders]
            geometry = {'type':'shear_tab_beams', 'girder': girders[0], 'FW': beams}
        elif len(beams) > 0 and len(beams) <= 4:
            col = columns[0]
            angle = analysis.SM.FrameObj.GetLocalAxes(col)[0] # Angle between column web parallel vector and X axis
            col_web_vec = np.array([np.cos(angle*2*np.pi/360), np.sin(angle*2*np.pi/360), 0])
            beam_vecs = np.array([members[beam].unitVector for beam in beams])
            norm = np.linalg.norm(np.round(col_web_vec * beam_vecs, 4), axis=1) # find beams parallel to column web
            flange_flange = [beams[i] for i in np.where(norm > 0)[0]]

            RBS = [beam for beam in flange_flange if beam in structure.frames]
            flange_flange = [ele for ele in flange_flange if ele not in RBS]
            flange_web = [beams[i] for i in np.where(norm == 0)[0]]

            geometry = {'type':'shear_tab_RBS_col', 'col': columns, 'FF': flange_flange, 'FW': flange_web, 'RBS': RBS}
        else:
            raise ValueError('ERROR: unknown connection geometry ({}, {})'.format(self.ID, elements))

        self.geometry = geometry

    def findICR(self, l_0, Xg, Yg, Ru, e):
        """Find the instantaneous center of rotation for a bolt group eccentricity analysis.

        Implements the ICR (Instantaneous Center of Rotation) method per AISC
        for eccentrically loaded bolt groups. Each bolt's deformation is
        proportional to its distance from the ICR, and the bolt force-deformation
        relationship uses the exponential model R = Ru * (1 - e^(-10*Delta))^0.55.
        The method computes the equilibrium error between the applied eccentric
        load moment and the resisting moment from bolt forces about the ICR.

        Args:
            l_0: Trial horizontal distance from the bolt group centroid to the ICR.
            Xg: Array of bolt X-coordinates relative to the group centroid.
            Yg: Array of bolt Y-coordinates relative to the group centroid.
            Ru: Ultimate shear strength of a single bolt (lb).
            e: Load eccentricity from the bolt group centroid (in).

        Returns:
            Tuple of (error, Ry_tot, M_tot) where error is the moment equilibrium
            residual, Ry_tot is the total vertical bolt resistance, and M_tot is
            the total moment resistance about the ICR.
        """
        Ir = np.sqrt((Xg + l_0)**2 + Yg**2)
        Ir_max = np.max(Ir)
        Delta = 0.34 * Ir/Ir_max
        R = Ru * (1.0 - np.exp(-10*Delta))**0.55
        M = Ir * R
        Ry = R * (l_0 + Xg)/Ir
        Rx = R * (l_0 + Yg)/Ir
        M_tot = sum(M)
        Ry_tot = sum(Ry)
        Rx_tot = sum(Rx)

        error = M_tot - Ry_tot * (e + l_0)
        if error < 0:
            error = 1e20
        return error, Ry_tot, M_tot

    def computeBoltGroupStrength(self, Xg, Yg, Ru, e, n_cols):
        """Compute bolt group shear and moment capacity using the ICR method.

        For concentric loading (e=0) or single-column bolt groups, the shear
        capacity is simply the sum of individual bolt strengths and moment
        capacity is infinite. For eccentric loading, the ICR location is found
        by minimizing the equilibrium error via scipy's bounded scalar
        minimization, then the total vertical resistance and moment capacity
        are extracted.

        Args:
            Xg: Array of bolt X-coordinates relative to the group centroid.
            Yg: Array of bolt Y-coordinates relative to the group centroid.
            Ru: Ultimate shear strength of a single bolt (lb).
            e: Load eccentricity from the bolt group centroid (in).
            n_cols: Number of bolt columns in the group.

        Returns:
            Tuple of (Ry_tot, M_tot) where Ry_tot is the total vertical shear
            capacity and M_tot is the moment capacity of the bolt group.
        """
        if e == 0 or n_cols == 1:
            return Ru*len(Xg), float('inf')
        def error(l_0):
            return self.findICR(l_0, Xg, Yg, Ru, e)[0]
        solution = minimize_scalar(error, bounds = (0, 10*max(Xg)), method = 'bounded')
        _, Ry_tot, M_tot = self.findICR(solution.x, Xg, Yg, Ru, e)
        return Ry_tot, M_tot

    def generateBoltCombinations(self, config, e, d_p):
        """Generate all feasible bolt layout combinations for a given plate depth.

        Produces bolt patterns ranging from 2 bolts up to the maximum that fits
        within the available plate depth, organized in a column-major grid layout.
        For each bolt count, computes the bolt group centroid coordinates, offsets
        each bolt position relative to the centroid, and determines the minimum
        plate dimensions required to satisfy edge distance and spacing requirements.

        Args:
            config: Configuration object with bolt spacing, edge distance, hole
                diameter, and max row/column counts.
            e: Load eccentricity (in), used to determine minimum plate width.
            d_p: Available plate depth (in), constraining the max number of bolt rows.

        Returns:
            Tuple of (Xg, Yg, cgx, cgy, n_rows, n_cols, plate_dims) where each
            is a list indexed by bolt combination. Xg/Yg are arrays of bolt
            coordinates relative to the centroid, cgx/cgy are centroid offsets,
            n_rows/n_cols are row and column counts, and plate_dims are
            [width, height] minimum plate dimensions.
        """
        row_space = config.shear_bolt_row_space
        edge_space = config.bolt_edge_space
        hole_d = config.shear_bolt_hole
        NX = config.shear_bolt_nx
        NY = min(config.shear_bolt_ny, int((d_p - 2*edge_space) / row_space))
        Xg = []
        Yg = []
        cgx = []
        cgy = []
        n_cols = []
        n_rows = []
        plate_dims = []
        n_max = NX * NY

        for i in range(2, n_max + 1):

            X = np.array([np.array([int(j/NY)*row_space, -(j%NY*row_space)]) for j in range(i)])
            xg, yg = np.average(X[:,0]), np.average(X[:,1])
            cgx.append(xg)
            cgy.append(yg)
            Xg.append(X[:,0] - xg)
            Yg.append(X[:,1] - yg)

            nx = int(np.ceil(i/NY)) # number of columns
            ny = int(min(i, NY)) # number of rows
            n_cols.append(nx)
            n_rows.append(ny)
            plate_dims.append([max(e, edge_space) + edge_space + hole_d/2 + (nx-1)*row_space, 2*edge_space + hole_d + (ny-1)*row_space])

        return Xg, Yg, cgx, cgy, n_rows, n_cols, plate_dims


    def designShearTab(self, failures, config, d_s, d_p, tw_s, tw_p, tf_s, tf_p, bf_s, bf_p, L_s, Vu, e, Vt, Pu, conn_type):
        """Design a shear tab connection checking all AISC limit states.

        Iterates over all feasible bolt combinations and plate thicknesses to
        find shear tab designs that satisfy every applicable limit state per
        AISC Steel Construction Manual. The checked limit states include:

        - Bolt group fracture (ICR method)
        - Flexural strength of plate (ductility and stiffener requirements)
        - Yielding of plate in shear (must govern over fracture for ductility)
        - Flexural rupture of plate at net section
        - Block shear rupture
        - Plate flexural buckling
        - Bearing failure of shear tab or beam web
        - Net area fracture of plate
        - Flexural torsional strength and stability
        - Local flange yielding and web local crippling (for FF connections)
        - Fillet weld sizing

        Stiffener plates are added when the plate flexural strength is
        insufficient to resist the applied moment. The conn_type string
        encodes whether the connection is flange-to-web or flange-to-flange
        and the number of beams framing in.

        Args:
            failures: Dictionary tracking the count of each limit state failure.
            config: Configuration object with bolt, plate, and weld parameters.
            d_s: Depth of the supported beam (in).
            d_p: Depth of the supporting member -- girder or column (in).
            tw_s: Web thickness of the supported beam (in).
            tw_p: Web thickness of the supporting member (in).
            tf_s: Flange thickness of the supported beam (in).
            tf_p: Flange thickness of the supporting member (in).
            bf_s: Flange width of the supported beam (in).
            bf_p: Flange width of the supporting member (in).
            L_s: Length of the supported beam (in).
            Vu: Factored shear demand in the major axis (lb).
            e: Eccentricity of the shear load from the bolt group centroid (in).
            Vt: Factored shear demand in the minor (torsional) axis (lb).
            Pu: Factored axial demand (lb).
            conn_type: String encoding the connection type (e.g. 'FW-gb-1',
                'FW-cb-1', 'FF-cb-1').

        Returns:
            Tuple of (feasible_solutions, failures) where feasible_solutions is a
            list of tuples describing each passing design (bolt layout, plate
            dimensions, weld size, stiffener details), and failures is the updated
            failure count dictionary.
        """
        row_space = config.shear_bolt_row_space
        edge_space = config.bolt_edge_space

        db = config.shear_bolt_d
        Fu = config.shear_bolt_Fu*1000 # lb
        E = config.E_imperial #psi

        Ru = 0.75*np.pi*(db/2)**2*config.shear_bolt_Fy*1000.0 # lb

        Fyp = config.shear_plate_Fy*1000 # psi
        Fup = config.shear_plate_Fu*1000 # psi
        Fy = config.Fy_imperial['W']  # psi

        Fexx = config.weld_strength*1000 # psi

        feasible_solutions = []

        Xg, Yg, cgx, cgy, n_rows, n_cols, min_plate_dims = self.generateBoltCombinations(config, e, d_s - 2*tf_s - 2)
        assert len(n_rows)*len(n_cols) > 0, 'ERROR: not enough space for shear bolts'

        for i in range(len(Xg)):
            nb = len(Xg[i])
            e += cgx[i]
            if conn_type in ('FW-gb-1', 'FW-cb-1'): # Astaneh eccentricity calculation
                e = max(e, nb)
            # Bolt group fracture limit state
            Ry, Mn = self.computeBoltGroupStrength(Xg[i], Yg[i], Ru, e, n_cols[i])
            Mu = Vu*e
            if Vu > Ry:
                failures['Vb'] += 1
                continue

            plate_w, plate_h = np.round(min_plate_dims[i][0]), np.round(min_plate_dims[i][1])

            Lw_stiffener = 0
            if conn_type == 'FW-gb-1' and d_s/d_p > 0.5:
                plate_h = np.round(d_p - 2*tf_p)
            elif conn_type == 'FW-cb-1':
                plate_h = np.round(max(plate_h, 0.33*(d_s - 2*tf_s)))

            for t in config.shear_plate_ts:

                plate_h = max(plate_h, min(d_s - 2*tf_s - 2, 4*Mu/(abs((0.9*Fyp)**2 - 3*(Fyp / (t*plate_h))**2)**0.5 *t)))

                depth_ratio = np.round(plate_h/d_s, 1)

                # Flexural strength of plate limit state (ductility)
                fv = Fyp / (t*plate_h) #shear stress
                Z = t * plate_h**2/4
                Fcr = (abs((0.9*Fyp)**2 - 3*fv**2))**0.5
                if Fcr*Z > Mn and conn_type != 'FW-gb-1':
                    failures['Mn_duct'] += 1
                    continue

                # Flexural strength of plate limit state (stiffener)
                n_sp, t_sp, w_sp, plate_w_sp, plate_h_sp, L_sp = 0, 0, 0, 0, 0, 0
                if Fcr*Z < Mu:
                    n_sp = 4
                    t_sp = min(t, np.round(tf_p/2))
                    w_sp = 5/16
                    plate_w_sp = (bf_p - tw_p)/2
                    plate_h_sp = (d_p - 2*tf_p)
                    L_sp = n_sp*(plate_h_sp + 2*plate_w_sp)

                CT = 2*Mu/plate_h# Compressive and tensile forces generated by moment eccentricity
                C = abs(CT + int(Pu > 0)*Pu - int(Pu < 0)*Pu)
                T = abs(CT + int(Pu < 0)*Pu - int(Pu > 0)*Pu)
                Vy = 0.6*Fyp*t*plate_h

                # Yielding of plate in shear limit state (plate yield must govern)
                if 0.9*Vy < Vu:
                    failures['Vy'] += 1
                    continue
                if Vy > Ry/0.75 and conn_type != 'FW-gb-1':
                    failures['Vy_duct'] += 1
                    continue                   

                # Flexural rupture of plate limit state
                Znet = t/4*(plate_h**2 - row_space**2*n_rows[i] *(n_rows[i]**2 - 1 )*(db+1/16)/plate_h)
                if 0.75*Fup*Znet < Mu:
                    failures['Znet'] += 1
                    continue



                # Block shear rupture limit state
                Ant = (edge_space + db/2) * (edge_space + db*n_rows[i]- db/2 + (n_rows[i] - 1)*row_space) - np.pi*(db/2)**2 * 1.25
                Anv = t*plate_w
                Agv = t*(plate_w - n_cols[i]*db)
                Rn = 0.6*min(Fup*Anv, Fyp*Agv) + 0.5*Fup*Ant
                if (Vy > Rn and conn_type != 'FW-gb-1') or 0.75*Rn < Vu:
                    failures['Vbsr'] += 1
                    continue

                

                # Plate flexural buckling limit state
                if (plate_h)*(Fyp/1000)**0.5 / (10*t*(475 + 280*(plate_h/plate_w)**2)**0.5) > 0.7:
                    failures['p_buck'] += 1
                    continue


                # Bearing failure of shear tab or beam web limit state
                Vbr = min(1.2*min(row_space, edge_space)*t*Fup, 2.4*db*t*Fup)*nb
                if 0.9*Vy > 0.75*Vbr and conn_type != 'FW-gb-1':
                    failures['Vbr'] += 1
                    continue

                # Net area fracture of plate limit state
                Vn = 0.6*Fup*(t*plate_h - 0.5*n_rows[i]*(db + 1/8)*t)
                if (Vy > Vn and conn_type != 'FW-gb-1') or 0.75*Vn < Vu:
                    failures['Vnaf'] += 1
                    continue

                # Flexural torsional strength limit state
                Mtn = (0.6*Fyp - Vt/(plate_h*t))*plate_h*t**2/2 + (2*Vu**2*bf_s*(tw_s + t)) / (0.9*Fy*L_s*tw_s**2)
                if Mtn < Vt*(tw_s + t)/2:
                    continue

                # Flexural torsional stability limit state (stiffener)
                if e > cgx[i]:
                    Rtn = 1500*np.pi*plate_h*t**3/(e - cgx[i])**2
                    if 0.9*Rtn < Vt:
                        continue


                # Local flange yielding limit state (stiffener)
                if conn_type == 'FF-cb-1':
                    R_n = 6.25*Fy*tf_p**2
                    if 0.9*R_n < max(C, T):
                        continue

                    # Web local crippling limit state (stiffener)
                    Rn = 0.8*tw_p**2 * (1+ 3*plate_h/(2*d_p) * (tw_p/tf_p)**1.5)*(E*Fy*tf_p/tw_p)**0.5

                    if 0.75*Rn < C:
                        continue

                # WELDS
                for w in config.shear_plate_welds:
                    if (t <= 1.4 and w > t) or (t > 1.4 and w > t - 1/16):
                        continue

                    if (w < 0.76*t and Fyp == 36000) or (w < 1.15*t and Fyp == 50000):
                        continue

                    L = plate_h

                    feasible_solutions.append(('shear_tab', n_rows[i], n_cols[i], len(Xg[i]), (plate_w, plate_h, t, depth_ratio), (w, L), (n_sp, t_sp, w_sp, L_sp, plate_h_sp, plate_w_sp)))


        assert feasible_solutions != [], 'ERROR, unsizable connection in node {}'.format(self.ID)

        return feasible_solutions, failures




    def designRBS(self, config, sec_info, members, geometry):
        """Design a reduced beam section (RBS) moment connection with continuity and doubler plates.

        Implements the AISC prequalified RBS (dogbone) moment connection design.
        For each RBS beam at the joint, iterates over combinations of cut
        parameters (a, b, c) representing the distance from the column face to
        the start of the cut, the length of the cut, and the depth of the cut,
        respectively. Selects the first combination where the flange force at
        the column face (Mf) does not exceed the plastic moment (Mpe).

        After sizing the RBS cuts, designs:
        - A bolted web shear connection for construction-phase loads.
        - Beam web-to-column flange fillet welds.
        - Continuity plates when the column flange is too thin to resist beam
          flange forces (per AISC thickness checks).
        - Doubler plates in the column panel zone when the strong-column
          weak-beam (SCWB) check fails or the panel zone shear capacity is
          insufficient.

        Args:
            config: Configuration object with bolt, plate, and weld parameters.
            sec_info: Dictionary of section property tables keyed by shape type.
            members: Dictionary of member_ID -> member objects.
            geometry: Connection geometry dictionary with 'col' and 'RBS' member lists.

        Returns:
            Tuple of ('RBS', RBS_designs, continuity_plate_dims, continuity_welds,
            doubler_plate_dims, doubler_welds) containing all design parameters
            for fabrication and costing.
        """
        row_space = config.shear_bolt_row_space
        edge_space = config.bolt_edge_space
        Fy = config.Fy_imperial['W'] # psi
        Fu = config.Fu # psi
        Ry = 1.1
        col = geometry['col'][0]
        col_sec = members[col].size
        Ac = sec_info['W'][col_sec]['A']
        tf_c = sec_info['W'][col_sec]['tf']
        tw_c = sec_info['W'][col_sec]['tw']
        bf_c = sec_info['W'][col_sec]['bf']
        d_c = sec_info['W'][col_sec]['d']
        Pc =  members[col].Pc
        Pr = members[col].maxP
        if Pc == 0: #case used for debugging only
            Pc = Pr
        Vrbs_s = []
        Mrbs_s = []
        Muv_s = []
        Mf_s = []
        Zx_b_s = []
        d_b_s = []
        tf_b_s = []
        RBS_designs = []
        for beam in geometry['RBS']:
            beam_sec = members[beam].size
            d = sec_info['W'][beam_sec]['d']
            bf_b = sec_info['W'][beam_sec]['bf']
            tf_b = sec_info['W'][beam_sec]['tf']
            Zx_b = sec_info['W'][beam_sec]['Zx']
            db = config.shear_bolt_d
            L = members[beam].L
            d_p =  d - 2*tf_b
            Vu = members[beam].maxV2
            Mu = members[beam].maxM3
            a_values = np.array([0.5, 0.6, 0.65, 0.7, 0.75])*bf_b
            b_values = np.array([0.65, 0.7, 0.75, 0.8, 0.85])*d
            c_values = np.array([0.15, 0.20, 0.25, 0.1])*bf_b

            d_b_s.append(d)
            tf_b_s.append(tf_b)

            RBS_cut = None
            for a in a_values:
                for b in b_values:
                    for c in c_values:
                        R = (4*c**2 + b**2)/(8*c)

                        Zrbs = Zx_b - 2*c*tf_b*(d - tf_b)

                        Mrbs = min(1.2, (Fy+Fu)/(2*Fy)) *Ry*Fy*Zrbs

                        w = 1.2*members[beam].gravityLoads['dead'] + 1.6*members[beam].gravityLoads['live'] #lb/in
                        Lrbs = L - 2*(a + b/2)
                        Vrbs_1 = 2*Mrbs/Lrbs + w*Lrbs/2
                        Vrbs_2 = 2*Mrbs/Lrbs - w*Lrbs/2
                        Muv = Vrbs_1*(a+b/2+d_c/2)
                        Mf = Mrbs + Vrbs_1*(a+b/2)
                        Mpe = Ry*Zx_b*Fy
                        Muv_s.append(Muv)
                        Mf_s.append(Mf)
                        Zx_b_s.append(Zx_b)

                        if Mf/Mpe > 1.0:
                            continue
                        RBS_cut = (a, b, c)
                        break

            assert RBS_cut is not None, 'ERROR: no RBS design possible'


            # Web shear connection for construction
            Vc = (members[beam].gravityLoads['construction'] + sec_info['W'][beam_sec]['W']/12)*L/2
            Ru = 0.75*np.pi*(db/2)**2*config.shear_bolt_Fy*1000.0 # lb
            nb = min(2, np.ceil(Ru/Vc))

            # Beam web to col flange weld
            plate_h = d - 4*tf_b
            plate_w = db + edge_space*2
            t_p = 3/8 # if used as a backing bar
            w_w1 = 3/16 # beam web plate weld thickness to col flange
            w_w2 = 5/16 # beam web-col flange weld thickness
            Lw = plate_h
            wf = 5/16
            Lf = 2*bf_b

            RBS_designs.append((a/bf_b, b/d, c/bf_b, R, nb, t_p, plate_h, plate_w, w_w1, w_w2, Lw, wf, Lf))

        RBS_designs = tuple(RBS_designs)

        # continuity plate design
        bf_b_max = max([sec_info['W'][members[beam].size]['bf'] for beam in geometry['RBS']])
        tf_max = max([sec_info['W'][members[beam].size]['tf'] for beam in geometry['RBS']])
        d_max = max([sec_info['W'][members[beam].size]['d'] for beam in geometry['RBS']])
        CP = bool(tf_c < max(bf_b_max/6, 0.4*(1.8*bf_b_max*tf_max)**0.5))

        n_cp = 0
        t_cp = 0
        plate_w_cp = 0
        plate_h_cp = 0
        w_cp = 0
        L_cp = 0
        if CP:
            t_cp = int(len(geometry['RBS']) == 1) * tf_max/2 + int(len(geometry['RBS']) != 1) * tf_max
            plate_w_cp = (bf_c - tw_c)/2
            plate_h_cp = (d_c - 2*tf_c)
            n_cp = 4

            # continuity plate welds
            w_cp = 5/16
            L_cp = n_cp*(plate_h_cp + 2*plate_w_cp)

        # SCWB check
        sum_Mc = sum(sec_info['W'][members[col].size]['Zx'] * (Fy - members[col].maxP/sec_info['W'][members[col].size]['A']) for col in geometry['col'])

        h = sum(members[col].L/2 for col in geometry['col'])
        # Panel Zone check
        if len(geometry['RBS']) == 1:
            sum_Mb = (1.1**2 * Fy * Zx_b_s[0] + Muv_s[0])
            Ru = (Mf_s[0]) / (d_b_s[0] - tf_b_s[0]) - sum_Mb/h
        else:
            sum_Mb = (1.1**2 * Fy * Zx_b_s[0] + Muv_s[0]) + (1.1**2 * Fy * Zx_b_s[1] + Muv_s[1])
            Ru = Mf_s[0] / (d_b_s[0] - tf_b_s[0]) + Mf_s[1] / (d_b_s[1] - tf_b_s[1])- sum_Mb/h

        Rn = int(Pr <= 0.4*Pc) * 0.6*Fy*d_c*tw_c + int(Pr > 0.4*Pc) * 0.6*Fy*d_c*tw_c * (1.4 - Pr/Pc)

        # Doubler plate design
        n_dp = 0 
        t_dp = 0
        plate_h_dp = 0
        plate_w_dp = 0
        w_dp = 0
        L_dp = 0
        if sum_Mc <= sum_Mb or Rn < Ru:
            t_dp = (d_max + d_c - 2*tf_c)/90
            
            n_dp = 1
            plate_h_dp = d_max - 2*tf_max
            plate_w_dp = d_c - 2*tf_c

            # doubler plate weld
            w_dp = 5/16
            L_dp = n_dp * 2*plate_h_dp

        return ('RBS', RBS_designs, (n_cp, t_cp, plate_w_cp, plate_h_cp), (w_cp, L_cp), (n_dp, t_dp, plate_h_dp, plate_w_dp), (w_dp, L_dp))



    def optimalConnectionSizing(self, structure, analysis, failures, coster):
        """Size optimal connections at this node by evaluating all feasible designs and selecting lowest cost.

        Dispatches to the appropriate connection design method based on the
        geometry type determined by determineConnectionGeometry. For each beam
        at the joint, generates all feasible shear tab designs (or RBS designs
        for moment frame beams), costs each one using the coster, and stores
        the minimum-cost solution in ``self.optimalConnectionDesign``.

        Connection types handled:
        - 'baseplate': No design needed; stored as a placeholder.
        - 'shear_tab_beams': Beam-to-girder shear tab connections (FW type).
        - 'shear_tab_RBS_col': Beam-to-column connections, including flange-web
          shear tabs (FW), flange-flange shear tabs (FF), and RBS moment
          connections. Non-W-shape columns are skipped.

        The eccentricity for each connection is computed based on the number of
        beams framing in and the supporting member geometry (clearances and
        edge distances).

        Args:
            structure: Structure object containing members, config, and section info.
            analysis: Analysis object (used for column local axis retrieval if needed).
            failures: Dictionary tracking limit state failure counts, updated in place.
            coster: Coster object with computeConnectionCost method.

        Returns:
            Updated failures dictionary.
        """
        members = structure.members
        config = structure.config
        sec_info = structure.sec_info
        geometry = self.geometry

        if geometry is None:
            return failures
        connection_type = geometry['type']
        if connection_type == 'baseplate':
            self.optimalConnectionDesign[('baseplate', None, None)] = [('baseplate', None, None)]
            return failures

        elif connection_type == 'shear_tab_beams':
            girder = geometry['girder']
            girder_sec = members[girder].size
            d_p = sec_info['W'][girder_sec]['d']
            tw_p = sec_info['W'][girder_sec]['tw']
            tf_p = sec_info['W'][girder_sec]['tf']
            bf_p = sec_info['W'][girder_sec]['bf']
            for beam in geometry['FW']:
                beam_sec = members[beam].size
                d_s = sec_info['W'][beam_sec]['d']
                tf_s = sec_info['W'][beam_sec]['tf']
                tw_s = sec_info['W'][beam_sec]['tw']
                bf_s = sec_info['W'][beam_sec]['bf']
                L_s = members[beam].L
                Vu = members[beam].maxV2
                Vt = members[beam].maxV3
                Pu = members[beam].maxP
                
                e = 0.0 + int(len(geometry['FW']) == 1)*((bf_p - tw_p)/2 - config.shear_plate_clearance) # one-sided full depth stiffener/shear plate
                feasible_solutions, failures = self.designShearTab(failures, config, d_s, d_p, tw_s, tw_p, tf_s, tf_p, bf_s, bf_p, L_s, Vu, e, Vt, Pu, 'FW-gb-{}'.format(len(geometry['FW'])))
                best_cost = float('inf')
                for solution in feasible_solutions:
                    result, breakdown = coster.computeConnectionCost(solution, self)
                    new_cost = result['total']
                    if new_cost < best_cost:
                        best_cost = new_cost
                        self.optimalConnectionDesign[('FW_shear_tab', beam, girder)] = [solution, result, breakdown]


        elif connection_type == 'shear_tab_RBS_col':
            col = geometry['col'][0]
            col_sec = members[col].size
            col_type = members[col].section_type
            if col_type != 'W':
                self.optimalConnectionDesign = None
                return failures


            d_p = sec_info['W'][col_sec]['d']
            tw_p = sec_info['W'][col_sec]['tw']
            tf_p = sec_info['W'][col_sec]['tf']
            bf_p = sec_info['W'][col_sec]['bf']

            for beam in geometry['FW']:
                beam_sec = members[beam].size
                d_s = sec_info['W'][beam_sec]['d']
                tf_s = sec_info['W'][beam_sec]['tf']
                tw_s = sec_info['W'][beam_sec]['tw']
                bf_s = sec_info['W'][beam_sec]['bf']
                L_s = members[beam].L
                Vu = members[beam].maxV2
                Vt = members[beam].maxV3
                Pu = members[beam].maxP
                best_cost = float('inf')


                e = 0.0 + int(len(geometry['FW']) == 1)*(config.shear_plate_clearance + config.bolt_edge_space + 
                    (bf_p - tw_p)/2.0)


                feasible_solutions, failures = self.designShearTab(failures, config, d_s, d_p, tw_s, tw_p, tf_s, tf_p, bf_s, bf_p, L_s, Vu, e, Vt, Pu, 'FW-cb-{}'.format(len(geometry['FW'])))
                best_cost = float('inf')
                for solution in feasible_solutions:
                    result, breakdown = coster.computeConnectionCost(solution, self)
                    new_cost = result['total']
                    if new_cost < best_cost:
                        best_cost = new_cost
                        self.optimalConnectionDesign[('FW_shear_tab', beam, col)] = [solution, result, breakdown]

            for beam in geometry['FF']:
                beam_sec = members[beam].size
                d_s = sec_info['W'][beam_sec]['d']
                tf_s = sec_info['W'][beam_sec]['tf']
                tw_s = sec_info['W'][beam_sec]['tw']
                bf_s = sec_info['W'][beam_sec]['bf']
                L_s = members[beam].L

                Vu = members[beam].maxV2
                Vt = members[beam].maxV3
                Pu = members[beam].maxP
                best_cost = float('inf')

                e = 0.0 + int(len(geometry['FF']) == 1)*(config.shear_plate_clearance + config.bolt_edge_space)
                feasible_solutions, failures = self.designShearTab(failures, config, d_s, d_p, tw_s, tw_p, tf_s, tf_p, bf_s, bf_p, L_s, Vu, e, Vt, Pu, 'FF-cb-{}'.format(len(geometry['FF'])))
                best_cost = float('inf')
                for solution in feasible_solutions:
                    result, breakdown = coster.computeConnectionCost(solution, self)
                    new_cost = result['total']
                    if new_cost < best_cost:
                        best_cost = new_cost
                        self.optimalConnectionDesign[('FF_shear_tab', beam, col)] = [solution, result, breakdown]


            if len(geometry['RBS']) != 0:
                solution = self.designRBS(config, sec_info, members, geometry)
                result, breakdown = coster.computeConnectionCost(solution, self)
                beam1 = geometry['RBS'][0]
                beam2 = None
                if len(geometry['RBS']) > 1:
                    beam2 = geometry['RBS'][1]
                self.optimalConnectionDesign[('RBS', beam1, beam2, col)] = [solution, result, breakdown]
        return failures
