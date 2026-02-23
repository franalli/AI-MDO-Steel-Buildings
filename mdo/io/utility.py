import os
import shutil
import datetime
import collections
import pandas as pd
import numpy as np
from mdo.model.element import Member
from mdo.model.node import Node
from mdo.model.structure import Structure
from mdo.cost.coster import Coster
import pickle

class Utility:
    """Orchestrates I/O, model initialization, and design bookkeeping for steel building optimization.

    Serves as the central utility layer between the SAP2000/ETABS analysis API and the
    optimization loop. Handles copying and loading structural models, reading AISC section
    catalogs, building the internal node/member representation, classifying members into
    design groups (composite beams, non-composite gravity, moment frames), computing
    geometric properties (effective flange widths, centroids, effective lengths), and
    persisting design summaries and cost data for parametric studies.
    """

    def __init__(self):
        """Initialize optimization state counters and empty result accumulators for all design groups."""
        self.topology_iteration = 0
        self.topology_converged = False
        self.localSearch = False
        self.sizing_iteration = 0

        # Composite Design Variables
        self.composite_design_failures = []
        self.composite_design_sections = []
        self.composite_design_actions = []
        self.composite_design_cambers = []
        self.composite_design_studs = []
        self.composite_design_degs = []
        self.composite_design_parameters = []
        self.frame_algorithm_info = []
        self.frame_algorithm_summary = []

        # Noncomposite Design Variables
        self.noncomposite_design_sections = []
        self.noncomposite_design_parameters = []
        self.noncomposite_design_splices = []

        # Frame Design Variables
        self.frame_design_sections = []
        self.frame_design_studs = []
        self.frame_design_parameters = []
        self.frame_design_splices = []

        # Connection Design Variables
        self.shear_tab_plates = []
        self.shear_tab_welds = []
        self.unique_shear_tab_b = []
        self.unique_shear_tab_p = []
        self.shear_tab_schedule = []      
        self.shear_tab_bolts = []

        self.RBS_plates = []
        self.RBS_welds = []
        self.RBS_bolts = []
        self.RBS_schedule = []
        self.RBS_cpdp = []



    def resetSizingLoopInfo(self):
        """Reset sizing loop state to initial values for a new sizing pass."""
        self.sizing_iteration = 0
        self.sizing_feasible = True
        self.sizing_converged = False

    def copySAPModel(self, src, dst):
        """Copy the SAP2000/ETABS model file from source to destination directory.

        Scans the source directory for a single .sdb (SAP2000) or .EDB (ETABS) file
        and copies it to the destination. Assumes only one model file exists in src.

        Args:
            src: Source directory path (must end with path separator).
            dst: Destination directory path (must end with path separator).

        Returns:
            Full path to the copied model file in the destination directory.
        """
        modelName = None
        for filename in os.listdir(src):
            if filename.endswith('.sdb') or filename.endswith('.EDB'):
                modelName = filename
                break # assume there is only one SAP sdb model in the origin folder
        assert modelName is not None, 'Error: no SAP2000 .sdb or ETABS .edb model in source folder!'

        # cannot copy the same file onto itself
        if src + modelName != dst + modelName:
            shutil.copy(src + modelName, dst)
        return dst + modelName

    def ensureDir(self, path):
        """Create the directory tree for the given path if it does not already exist.

        Args:
            path: File or directory path whose parent directories should be created.

        Returns:
            The original path, unchanged.
        """
        directory = os.path.dirname(path)
        if not os.path.exists(directory):
            os.makedirs(directory)
        return path

    def saveCheckpoint(self, structure, coster, analysis, config, label = None, parametric = None, cost_info = False):
        """Save current optimization state and SAP model to a timestamped checkpoint directory.

        Serializes the Structure, Coster, and topology iteration counter to a pickle
        file, then copies the current SAP/ETABS model into the same checkpoint folder.
        The directory name is derived from the label and either a parametric index or
        the current date/time.

        Args:
            structure: Current Structure object with all member designs.
            coster: Current Coster object with accumulated cost data.
            analysis: Analysis wrapper (used indirectly via config for model path).
            config: Configuration object; must have saveCheckpoints and destination_path.
            label: Optional string prefix for the checkpoint directory name.
            parametric: Optional parametric study index; overrides timestamp naming.
            cost_info: Reserved flag for future cost-specific checkpoint content.
        """

        if not config.saveCheckpoints:
            return
        date = datetime.datetime.now()
        if parametric is not None:
            name = '{}_{}'.format(label, str(parametric))
        else:
            name = '{}_{}-{}-{}-{}'.format(label, date.month, date.day, date.hour, date.minute)
        path = self.ensureDir('./checkpoints/{}/'.format(name))
        data = [structure, coster, self.topology_iteration]
        with open(path + 'data.pkl', 'wb') as f:
            pickle.dump(data, f)

        self.copySAPModel(config.destination_path, path)
        print ('\n---Checkpoint ' + name + ' saved!---\n')

    def loadCheckpoint(self, path):
        """Load a previously saved checkpoint from disk.

        Args:
            path: Directory path containing the data.pkl checkpoint file.

        Returns:
            Deserialized list of [Structure, Coster, topology_iteration].
        """
        with open(path + 'data.pkl', 'rb') as f:
            return pickle.load(f)

    def distance(self, x1, y1, z1, x2, y2, z2):
        """Compute Euclidean distance between two 3D points.

        Args:
            x1: X-coordinate of first point.
            y1: Y-coordinate of first point.
            z1: Z-coordinate of first point.
            x2: X-coordinate of second point.
            y2: Y-coordinate of second point.
            z2: Z-coordinate of second point.

        Returns:
            Scalar distance between the two points.
        """
        return ((x1 - x2)**2 + (y1 - y2)**2 + (z1 - z2)**2)**0.5


    def readSectionData(self, config, mode):
        """Read and parse AISC steel section catalogs into ordered dictionaries by shape type.

        Loads CSV files for W, ROUND (HSS round), SQUARE (HSS rectangular), C (channel),
        and L (angle) shapes. Each catalog is sorted by cross-sectional area and indexed
        by AISC Manual Label. In eval mode or when no custom catalog is found, falls back
        to the default metric or imperial catalog shipped with the package. Moment of
        inertia and section modulus values are rescaled from their compact CSV units
        (e.g., Ix/10^6) back to native units for metric catalogs.

        Also assigns a random unique color to each W-shape for visualization.

        Args:
            config: Configuration object with sec_info_path, units, and seed.
            mode: 'eval' forces use of the default full catalog; any other value
                  tries the project-specific catalog first.

        Returns:
            Dictionary keyed by shape type ('W', 'SQUARE', 'ROUND', 'C', 'L'),
            each mapping AISC label strings to OrderedDicts of section properties.
        """

        try:
            # in eval mode load the full section catalogs
            if mode == 'eval':
                raise FileNotFoundError('Eval mode requires full section catalogs')
            sec_info_W = pd.read_csv(config.sec_info_path + 'W.txt', sep=',', encoding='utf-8').sort_values(['A','d'], ascending=True).set_index('AISC_Manual_Label')
            sec_info_ROUND = pd.read_csv(config.sec_info_path + 'ROUND.txt', sep=',', encoding='utf-8').sort_values(['A','OD'], ascending=True).set_index('AISC_Manual_Label')
            sec_info_SQUARE = pd.read_csv(config.sec_info_path + 'SQUARE.txt', sep=',', encoding='utf-8').sort_values(['A','B'], ascending=True).set_index('AISC_Manual_Label')
            sec_info_C = pd.read_csv(config.sec_info_path + 'C.txt', sep=',', encoding='utf-8').sort_values(['A','d'], ascending=True).set_index('AISC_Manual_Label')
            sec_info_L = pd.read_csv(config.sec_info_path + 'L.txt', sep=',', encoding='utf-8').sort_values(['A','d'], ascending=True).set_index('AISC_Manual_Label')
        except (FileNotFoundError, OSError):
            print('\n----> WARNING: No custom section catalog found - using default catalog')
            if config.units == 'metric':
                sec_info_W = pd.read_csv('./data/sec_info/metric/W.txt', sep=',', encoding='utf-8').sort_values(['A','d'], ascending=True).set_index('AISC_Manual_Label')
                sec_info_ROUND = pd.read_csv('./data/sec_info/metric/ROUND.txt', sep=',', encoding='utf-8').sort_values(['A','OD'], ascending=True).set_index('AISC_Manual_Label')
                sec_info_SQUARE = pd.read_csv('./data/sec_info/metric/SQUARE.txt', sep=',', encoding='utf-8').sort_values(['A','B'], ascending=True).set_index('AISC_Manual_Label')
                sec_info_C = pd.read_csv('./data/sec_info/metric/C.txt', sep=',', encoding='utf-8').sort_values(['A','d'], ascending=True).set_index('AISC_Manual_Label')
                sec_info_L = pd.read_csv('./data/sec_info/metric/L.txt', sep=',', encoding='utf-8').sort_values(['A','d'], ascending=True).set_index('AISC_Manual_Label')
            else:
                sec_info_W = pd.read_csv('./data/sec_info/imperial/W.txt', sep=',', encoding='utf-8').sort_values(['A','d'], ascending=True).set_index('AISC_Manual_Label')
                sec_info_ROUND = pd.read_csv('./data/sec_info/imperial/ROUND.txt', sep=',', encoding='utf-8').sort_values(['A','OD'], ascending=True).set_index('AISC_Manual_Label')
                sec_info_SQUARE = pd.read_csv('./data/sec_info/imperial/SQUARE.txt', sep=',', encoding='utf-8').sort_values(['A','B'], ascending=True).set_index('AISC_Manual_Label')
                sec_info_C = pd.read_csv('./data/sec_info/imperial/C.txt', sep=',', encoding='utf-8').sort_values(['A','d'], ascending=True).set_index('AISC_Manual_Label')
                sec_info_L = pd.read_csv('./data/sec_info/imperial/L.txt', sep=',', encoding='utf-8').sort_values(['A','d'], ascending=True).set_index('AISC_Manual_Label')


        W_dict = collections.OrderedDict()
        for entry in sec_info_W.index:
            A = sec_info_W.loc[entry,'A']
            Av = sec_info_W.loc[entry,'Av']
            tnom = sec_info_W.loc[entry,'tnom']
            W = sec_info_W.loc[entry,'W']
            if config.units == 'metric':
                Ix = sec_info_W.loc[entry,'Ix / 106']*10**6
                Iy = sec_info_W.loc[entry,'Iy / 106']*10**6
                Zx = sec_info_W.loc[entry,'Zx / 103']*10**3
                Zy = sec_info_W.loc[entry,'Zy / 103']*10**3
                Sx = sec_info_W.loc[entry,'Sx / 103']*10**3
                Sy = sec_info_W.loc[entry,'Sy / 103']*10**3
                J = sec_info_W.loc[entry,'J / 103']*10**3
            else:
                Ix = sec_info_W.loc[entry,'Ix']
                Iy = sec_info_W.loc[entry,'Iy']
                Zx = sec_info_W.loc[entry,'Zx']
                Zy = sec_info_W.loc[entry,'Zy']
                Sx = sec_info_W.loc[entry,'Sx']
                Sy = sec_info_W.loc[entry,'Sy']
                J = sec_info_W.loc[entry,'J']             
            d = sec_info_W.loc[entry,'d']
            b_t = sec_info_W.loc[entry,'bf/2tf']
            bf = sec_info_W.loc[entry,'bf']
            tf = sec_info_W.loc[entry,'tf']
            tw = sec_info_W.loc[entry,'tw']
            h_tw = sec_info_W.loc[entry,'h/tw']

            rts = sec_info_W.loc[entry,'rts']
            rx = sec_info_W.loc[entry,'rx']
            ry = sec_info_W.loc[entry,'ry']
            W_dict[entry] = {'A':A,'Av':Av,'Ix':Ix,'Iy':Iy,'Zx':Zx,'Zy':Zy,'Sx':Sx,'Sy':Sy,'tnom':tnom,'W':W,'d':d,'b_t':b_t,'bf':bf,'tf':tf,'tw':tw,'h_tw':h_tw,'J':J,'rts':rts,'rx':rx,'ry':ry}

        sizes = list(W_dict.keys())
        self.W_colors = collections.defaultdict(int)
        np.random.seed(config.seed)
        colors = list(range(0, 255**3, 1))
        for size in sizes:
            self.W_colors[size] = colors[np.random.randint(len(colors))]       


        ROUND_dict = collections.OrderedDict()
        for entry in sec_info_ROUND.index:
            A = sec_info_ROUND.loc[entry,'A']
            Av = sec_info_ROUND.loc[entry,'Av']
            tnom = sec_info_ROUND.loc[entry,'tnom']
            W = sec_info_ROUND.loc[entry,'W']
            if config.units == 'metric':
                I = sec_info_ROUND.loc[entry,'Ix / 106']*10**6
                Z = sec_info_ROUND.loc[entry,'Zx / 103']*10**3
                S = sec_info_ROUND.loc[entry,'Sx / 103']*10**3
                J = sec_info_ROUND.loc[entry,'J / 103']*10**3
            else:
                I = sec_info_ROUND.loc[entry,'Ix']
                Z = sec_info_ROUND.loc[entry,'Zx']
                S = sec_info_ROUND.loc[entry,'Sx']
                J = sec_info_ROUND.loc[entry,'J']
            D = sec_info_ROUND.loc[entry,'OD']
            d_t = sec_info_ROUND.loc[entry,'D/t']
            r = sec_info_ROUND.loc[entry,'rx']
            ROUND_dict[entry] = {'A':A,'Av':Av,'I':I,'Z':Z,'S':S,'tnom':tnom,'W':W,'J':J,'r':r,'D':D,'d_t':d_t}

        SQUARE_dict = collections.OrderedDict()
        for entry in sec_info_SQUARE.index:
            A = sec_info_SQUARE.loc[entry,'A']
            B = sec_info_SQUARE.loc[entry,'B']
            b = sec_info_SQUARE.loc[entry,'b']
            tnom = sec_info_SQUARE.loc[entry,'tnom']
            H = sec_info_SQUARE.loc[entry,'Ht']
            W = sec_info_SQUARE.loc[entry,'W']
            if config.units == 'metric':
                Ix = sec_info_SQUARE.loc[entry,'Ix / 106']*10**6
                Iy = sec_info_SQUARE.loc[entry,'Iy / 106']*10**6
                Z = sec_info_SQUARE.loc[entry,'Zx / 103']*10**3
                S = sec_info_SQUARE.loc[entry,'Sx / 103']*10**3
                J = sec_info_SQUARE.loc[entry,'J / 103']*10**3
            else:
                Ix = sec_info_SQUARE.loc[entry,'Ix']
                Iy = sec_info_SQUARE.loc[entry,'Iy']
                Z = sec_info_SQUARE.loc[entry,'Zx']
                S = sec_info_SQUARE.loc[entry,'Sx']
                J = sec_info_SQUARE.loc[entry,'J']              
            D = sec_info_SQUARE.loc[entry,'OD']
            b_t = sec_info_SQUARE.loc[entry,'b/tdes']
            h_t = sec_info_SQUARE.loc[entry,'h/tdes']
            t = sec_info_SQUARE.loc[entry,'tdes']
            r = sec_info_SQUARE.loc[entry,'rx']
            Av = 2*t*H

            SQUARE_dict[entry] = {'tnom':tnom,'A':A,'Av':Av,'b':b,'B':B,'W':W,'Ix':Ix,'Iy':Iy,'S':S,'Z':Z,'r':r,'t':t,'b_t':b_t,'h_t':h_t,'J':J,'H':H}

        C_dict = collections.OrderedDict()
        for entry in sec_info_C.index:
            A = sec_info_C.loc[entry,'A']
            Av = sec_info_C.loc[entry,'Av']
            d = sec_info_C.loc[entry,'d']
            W = sec_info_C.loc[entry,'W']
            if config.units == 'metric':
                Ix= sec_info_C.loc[entry,'Ix / 106']*10**6
                Iy = sec_info_C.loc[entry,'Iy / 106']*10**6
                Zx = sec_info_C.loc[entry,'Zx / 103']*10**3
                Zy = sec_info_C.loc[entry,'Zy / 103']*10**3
                Sx = sec_info_C.loc[entry,'Sx / 103']*10**3
                Sy = sec_info_C.loc[entry,'Sy / 103']*10**3
                J = sec_info_C.loc[entry,'J / 103']*10**3
                Cw = sec_info_C.loc[entry,'Cw / 109']*10**9
            else:
                Ix= sec_info_C.loc[entry,'Ix']
                Iy = sec_info_C.loc[entry,'Iy']
                Zx = sec_info_C.loc[entry,'Zx']
                Zy = sec_info_C.loc[entry,'Zy']
                Sx = sec_info_C.loc[entry,'Sx']
                Sy = sec_info_C.loc[entry,'Sy']
                J = sec_info_C.loc[entry,'J']
                Cw = sec_info_C.loc[entry,'Cw']           
            b_t = sec_info_C.loc[entry,'b/t']
            bf = sec_info_C.loc[entry,'bf']
            tf = sec_info_C.loc[entry,'tf']
            tw = sec_info_C.loc[entry,'tw']
            h_tw = sec_info_C.loc[entry,'h/tw']
            rts = sec_info_C.loc[entry,'rts']
            rx = sec_info_C.loc[entry,'rx']
            ry = sec_info_C.loc[entry,'ry']
            H = sec_info_C.loc[entry,'H']
            ro = sec_info_C.loc[entry,'ro']
            C_dict[entry] = {'Cw':Cw,'H':H,'ro':ro,'W':W,'tw':tw,'tf':tf,'rx':rx,'ry':ry,'d':d,'b_t':b_t,'bf':bf,'h_tw':h_tw,'Sx':Sx,'Sy':Sy,'J':J,'rts':rts,'Ix':Ix,'Iy':Iy,'Zx':Zx,'Zy':Zy,'A':A,'Av':Av}

        L_dict = collections.OrderedDict()
        for entry in sec_info_L.index:
            A = sec_info_L.loc[entry,'A']
            Av = sec_info_L.loc[entry,'Av']
            d = sec_info_L.loc[entry,'d']
            W = sec_info_L.loc[entry,'W']
            if config.units == 'metric':
                Ix= sec_info_L.loc[entry,'Ix / 106']*10**6
                Iy = sec_info_L.loc[entry,'Iy / 106']*10**6
                Iz = sec_info_L.loc[entry,'Iz / 106']*10**6
                Sx = sec_info_L.loc[entry,'Sx / 103']*10**3
                Sy = sec_info_L.loc[entry,'Sy / 103']*10**3
                J = sec_info_L.loc[entry,'J / 103']*10**3
            else:
                Ix= sec_info_L.loc[entry,'Ix']
                Iy = sec_info_L.loc[entry,'Iy']
                Iz = sec_info_L.loc[entry,'Iz']
                Sx = sec_info_L.loc[entry,'Sx']
                Sy = sec_info_L.loc[entry,'Sy']
                J = sec_info_L.loc[entry,'J']             
            b = sec_info_L.loc[entry,'b']
            b_t = sec_info_L.loc[entry,'b/t']
            t = sec_info_L.loc[entry,'t']
            rx = sec_info_L.loc[entry,'rx']
            ry = sec_info_L.loc[entry,'ry']
            rz = sec_info_L.loc[entry,'rz']
            L_dict[entry] = {'W':W,'t':t,'rx':rx,'ry':ry,'rz':rz,'d':d,'b_t':b_t,'b':b,'Sx':Sx,'Sy':Sy,'Iz':Iz,'Ix':Ix,'Iy':Iy,'A':A,'Av':Av,'J':J}


        sec_info = {'W':W_dict,'SQUARE':SQUARE_dict,'ROUND':ROUND_dict,'C':C_dict,'L':L_dict}
        return sec_info

    def determineSectionType(self, section):
        """Determine the AISC section shape type from its label string.

        Parses the leading characters of an AISC section name to classify it as
        a W-shape, channel (C), angle (L), round HSS, or square/rectangular HSS.

        Args:
            section: AISC Manual Label string (e.g., 'W14X22', 'HSS6X6X0.5').

        Returns:
            One of 'W', 'C', 'L', 'ROUND', 'SQUARE', or None if unrecognized.
        """
        if section[0] in ['L', 'C', 'W']:
            return section [0]
        elif section[:3] == 'HSS':
            if len(section.split('X')) == 2:
                return 'ROUND'
            else:
                return 'SQUARE'
        else:
            return None

    def ensureNomenclature(self, member, x1, y1, z1, x2, y2, z2, SM, config, roof_z):
        """Ensure member labels follow naming conventions based on orientation and type.

        Renames members in the SAP model that lack a recognized prefix (CO, BE, BR)
        by inferring their structural role from end-node geometry: vertical members
        become columns (CO_), diagonal members become braces (BR_H_ or BR_V_),
        and horizontal members become beams (BE_). Roof-level beams on non-composite
        roofs additionally receive an NC_ prefix.

        Args:
            member: Current SAP member label string.
            x1: X-coordinate of start node.
            y1: Y-coordinate of start node.
            z1: Z-coordinate of start node.
            x2: X-coordinate of end node.
            y2: Y-coordinate of end node.
            z2: Z-coordinate of end node.
            SM: SAP2000/ETABS API model object.
            config: Configuration object with composite_roof flag.
            roof_z: Z-elevation of the roof level.

        Returns:
            The (possibly renamed) member label string.
        """
        prefix0 = ''
        if not config.composite_roof and (z1 == z2 == roof_z) and 'NC' not in member:
            prefix0 = 'NC_'

        if 'CO' not in member and 'BE' not in member and 'BR' not in member:
            if x1 == x2 and y1 == y2:
                prefix = 'CO_'
            elif z1 == z2 and y1 != y2 and x1 != x2:
                prefix = 'BR_H_'
            elif z1 != z2 and (x1 != x2 or y1 != y2):
                prefix = 'BR_V_'
            else:
                prefix = 'BE_'

            new_label = prefix0 + prefix + member
            SM.FrameObj.ChangeName(member, new_label)
            return new_label
        return member

    def updateNodeToElementMap(self, nodes, members):
        """Build a mapping from each node ID to the list of member IDs connected to it.

        Args:
            nodes: Dictionary of node_ID -> Node objects.
            members: Dictionary of member_ID -> Member objects.

        Returns:
            defaultdict mapping each node_ID to a list of connected member_ID strings.
        """
        currentNodeToElementMap = collections.defaultdict(list)
        for node_ID in nodes:
            node = nodes[node_ID]
            currentNodeToElementMap[node_ID] = node.findCurrentMembersConnected(self, members)
        return currentNodeToElementMap

    def isFrame(self, member_ID, nodes, members):
        """Determine whether a member is part of a moment frame.

        A member qualifies as a moment frame element if: (1) its label contains 'MF'
        (manual override), or it satisfies all of: (2) both ends are moment-fixed
        (no M3 releases), (3) it is not a cantilever, and (4) at least one adjacent
        non-parallel member at either end also has both ends moment-fixed, indicating
        a rigid frame joint.

        Args:
            member_ID: Label string of the member to classify.
            nodes: Dictionary of node_ID -> Node objects.
            members: Dictionary of member_ID -> Member objects.

        Returns:
            True if the member is part of a moment-resisting frame, False otherwise.
        """
        start_node = members[member_ID].start_node
        end_node = members[member_ID].end_node

        # NOTE: Fixity = True => release activated

        # sufficient condition: manual overwrite in label
        if 'MF' in member_ID:
            return True

        # necessary condition 1: both ends fixed (if sum is 1 at least one is released (True))
        if (members[member_ID].M3I + members[member_ID].M3J):
            return False

        # weed out cantilevers
        if len(start_node.members_connected) == 1 or len(end_node.members_connected) == 1:
            return False

        # necessary condition 2: at least one other element at either end is fixed at both ends and isn't parallel
        adjacent_members = set(start_node.members_connected + end_node.members_connected)
        adjacent_members.remove(member_ID)
        for adjacent_member in adjacent_members:
            if not (members[adjacent_member].M3I + members[adjacent_member].M3J) and not (members[adjacent_member].unitVector == members[member_ID].unitVector).all():
                return True
        return False


    def findMemberCentroids(self, nodes, members):
        """Compute and store the geometric midpoint of each member as its centroid.

        The centroid is the average of start and end node coordinates, rounded to
        one decimal place. Results are stored in each Member's centroid attribute
        as a [x, y, z] list.

        Args:
            nodes: Dictionary of node_ID -> Node objects.
            members: Dictionary of member_ID -> Member objects.
        """
        for member_ID in list(members.keys()):
            member = members[member_ID]
            start_node = member.start_node
            end_node = member.end_node
            x1, y1, z1 = start_node.x, start_node.y, start_node.z
            x2, y2, z2 = end_node.x, end_node.y, end_node.z
            member.centroid = [float(np.around((x2+x1)*10.0/2.0, 0)/10.0), float(np.around((y2+y1)*10.0/2.0, 0)/10.0), float(np.around((z2+z1)*10.0/2.0, 0)/10.0)] 

    def isParallel(self, member):
        """Check if a beam is parallel to the metal deck span direction.

        A beam is considered parallel if its label contains 'P' (manual override)
        or if all four bending releases (M2I, M2J, M3I, M3J) are activated, which
        is the convention for beams running parallel to the deck ribs.

        Args:
            member: Member object to check.

        Returns:
            True if the beam is parallel to the deck, False otherwise.
        """
        # label overwrite
        if 'P' in member.ID:
            return True
        # beams parallel to the deck are pinned at both ends always
        return (member.M2I * member.M2J * member.M3I * member.M3J)


    def determineBeff(self, config, member_ID, nodes, members, stories, beamToLevels):
        """Calculate the effective concrete flange width and tributary width for a composite beam.

        Implements AISC 360 effective width rules: beff is the lesser of span/8 (edge)
        or span/4 (interior) and half the distance to the nearest parallel beam on each
        side. For 2D frames, uses the configured tributary width directly. Parallel beams
        on the same level are identified by matching unit vectors, then filtered to those
        whose span overlaps the target beam's centroid.

        Args:
            config: Configuration object with dimensionality, trib_width, and deck settings.
            member_ID: Label of the beam to evaluate.
            nodes: Dictionary of node_ID -> Node objects.
            members: Dictionary of member_ID -> Member objects.
            stories: Dictionary mapping floor z-elevations to integer story indices.
            beamToLevels: Dictionary mapping story index to list of beam member_IDs at that level.

        Returns:
            Tuple of (beff, trib_width) in model length units.
        """
        member = members[member_ID]
        uv = member.unitVector
        z1 = member.start_node.z
        z2 = member.end_node.z
        sameLevelBeams = list(beamToLevels[stories[z1]])
        sameLevelBeams.remove(member_ID)
        parallelBeams = list(filter(lambda x: (members[x].unitVector == uv).all(), sameLevelBeams))
        closestBeams = sorted(parallelBeams, key = lambda x: self.distance( *(member.centroid + members[x].centroid)))
        closestBeams = list(filter(lambda x: members[x].start_node not in [member.start_node, member.end_node] 
            and members[x].end_node not in [member.start_node, member.end_node], closestBeams)) # filter adjacent beams

        assert member.start_node.x == member.end_node.x or member.start_node.y == member.end_node.y, 'NEED TO DEFINE LOGIC FOR NON-AXIS ALIGNED BEAMS'

        # Analyzing 2D lateral frames
        if config.dimensionality == 2:
            trib_width = config.trib_width * 12.0
            beff = min(trib_width, member.L/8.0)

        # x-aligned beam
        elif member.start_node.y == member.end_node.y:

            beffCandidates = list(filter(lambda x: member.centroid[0] >= min(members[x].start_node.x, members[x].end_node.x) 
                and member.centroid[0] <= max(members[x].start_node.x, members[x].end_node.x), closestBeams))

            beam1 = members[beffCandidates[0]]
            candidate_ys = [members[ele].centroid[1] for ele in beffCandidates]
            # edge beam
            if member.centroid[1] >= np.max(candidate_ys) or member.centroid[1] <= np.min(candidate_ys):
                beff = min(self.distance(*(member.centroid + beam1.centroid)) / 2.0, member.L / 8.0)
                trib_width = self.distance(*(member.centroid + beam1.centroid)) / 2.0
            else:
                beam2 = members[beffCandidates[1]]
                beff = min((self.distance(*(member.centroid + beam1.centroid)) + self.distance(*(member.centroid + beam2.centroid))) / 2.0, member.L / 4.0)
                trib_width = (self.distance(*(member.centroid + beam1.centroid)) + self.distance(*(member.centroid + beam2.centroid))) / 2.0


        # y-aligned beam
        elif member.start_node.x == member.end_node.x:
            beffCandidates = list(filter(lambda x: member.centroid[1] >= min(members[x].start_node.y, members[x].end_node.y) 
                and member.centroid[1] <= max(members[x].start_node.y, members[x].end_node.y), closestBeams))
            beam1 = members[beffCandidates[0]]
            candidate_xs = [members[ele].centroid[0] for ele in beffCandidates]

            # edge beam
            if member.centroid[0] >= np.max(candidate_xs) or member.centroid[0] <= np.min(candidate_xs):
                beff = min(self.distance(*(member.centroid + beam1.centroid)) / 2.0, member.L / 8.0)
                trib_width = self.distance(*(member.centroid + beam1.centroid)) / 2.0
            else:
                beam2 = members[beffCandidates[1]]
                beff = min((self.distance(*(member.centroid + beam1.centroid)) + self.distance(*(member.centroid + beam2.centroid))) / 2.0, member.L / 4.0)
                trib_width = (self.distance(*(member.centroid + beam1.centroid)) + self.distance(*(member.centroid + beam2.centroid))) / 2.0

        return beff, trib_width

    def retrieveGravityLoads(self, member_ID, members, SM):
        """Retrieve distributed gravity load magnitudes for a member from the SAP/ETABS model.

        Queries the API for all distributed load patterns on the member and accumulates
        their absolute values by load type (dead, construction, live, reducible live).

        Args:
            member_ID: Label of the member to query.
            members: Dictionary of member_ID -> Member objects (unused, kept for interface).
            SM: SAP2000/ETABS API model object.

        Returns:
            Dictionary with keys 'construction', 'dead', 'live', 'rlive' mapping to
            the summed distributed load magnitudes. Returns zeros if the query fails.
        """
        constructionLoad = 0.0
        deadLoad = 0.0
        liveLoad = 0.0
        rLiveLoad = 0.0
        try:
            # If the element does have distributed load patterns
            distLoads = SM.FrameObj.GetLoadDistributed(member_ID)
            for i in range(distLoads[0]):
                if 'dead' in distLoads[2][i].lower():
                    deadLoad += abs(distLoads[10][i])
                if 'construction' in distLoads[2][i].lower():
                    constructionLoad += abs(distLoads[10][i])
                if 'live' in distLoads[2][i].lower():
                    liveLoad += abs(distLoads[10][i])
                if 'rlive' in distLoads[2][i].lower():
                    rLiveLoad += abs(distLoads[10][i])
        except (IndexError, TypeError, AttributeError):
            return {'construction': 0, 'dead': 0, 'live': 0, 'rlive': 0}
        return {'construction': constructionLoad, 'dead': deadLoad, 'live': liveLoad, 'rlive': rLiveLoad}

    def assembleNodePairs(self, nodes, stories, criticalNodes):
        """Assemble vertically aligned node pairs on adjacent stories for interstory drift checks.

        Finds all node pairs that share the same (x, y) plan location, occupy consecutive
        story levels, and where at least one node is in the critical set (i.e., connected
        to a moment frame). These pairs define the drift measurement points.

        Args:
            nodes: Dictionary of node_ID -> Node objects.
            stories: Dictionary mapping floor z-elevations to integer story indices.
            criticalNodes: Set of node_IDs connected to moment frame members.

        Returns:
            List of [upper_node_ID, lower_node_ID] pairs for drift evaluation.
        """
        pairs = []
        for node_ID1 in nodes:
            for node_ID2 in nodes:
                node1 = nodes[node_ID1]
                node2 = nodes[node_ID2]
                x1, y1, z1, x2, y2, z2 = node1.x, node1.y, node1.z, node2.x, node2.y, node2.z
                if z2 > z1 and x1 == x2 and y1 == y2 and (node_ID1 in criticalNodes or node_ID2 in criticalNodes):
                    if stories[z2] - stories[z1] == 1:
                        pairs.append([node_ID2, node_ID1])
        return pairs

    def findVerticallyAlignedBeams(self, members, nodes, frames, beamToLevels):
        """Find pairs of moment frame beams that are vertically aligned across adjacent stories.

        Identifies beam pairs where the upper and lower beams share the same (x, y)
        centroid and both belong to moment frames. These pairs are used to enforce
        strong-column-weak-beam sizing constraints during optimization.

        Args:
            members: Dictionary of member_ID -> Member objects.
            nodes: Dictionary of node_ID -> Node objects.
            frames: List of member_IDs classified as moment frame elements.
            beamToLevels: Dictionary mapping story index to list of beam member_IDs.

        Returns:
            List of [upper_beam_ID, lower_beam_ID] pairs.
        """
        beam_pairs = []
        for i in range(2, len(beamToLevels)):
            for beam_top in beamToLevels[i]:
                x1 = members[beam_top].centroid[0]
                y1 = members[beam_top].centroid[1]
                z1 = members[beam_top].centroid[2]
                for beam_bot in beamToLevels[i - 1]:
                    x2 = members[beam_bot].centroid[0]
                    y2 = members[beam_bot].centroid[1]
                    z2 = members[beam_bot].centroid[2]
                    if x1 == x2 and y1 == y2 and beam_top in frames and beam_bot in frames:
                        beam_pairs.append([beam_top, beam_bot])
        return beam_pairs



    def initializeNodesAndElements(self, config, analysis):
        """Parse the SAP/ETABS model to create all Node and Member objects and classify them into design groups.

        Iterates over every point and frame object in the active model, constructing
        Node and Member instances with their coordinates, end releases, section
        properties, and material strengths. Members are renamed per naming conventions
        (CO_, BE_, BR_) and classified into three SAP groups: FRAMES (moment frame
        beams and columns), COMPOSITE_GRAVITY (floor beams), and NONCOMPOSITE_GRAVITY
        (gravity columns, braces). For each beam, the effective flange width, tributary
        width, and gravity load patterns are also determined.

        Args:
            config: Configuration object with model paths, units, material properties,
                    buckling factors K/tau, and design flags.
            analysis: Analysis wrapper providing the SAP2000/ETABS API handle (SM).

        Returns:
            Tuple of (nodes, supportNodes, criticalNodes, members, nonRemovable,
            memberGroups, interstoryDependencies, beam_pairs, col_locations) where
            memberGroups is a dict with 'composites', 'noncomposites', 'frames' lists.
        """
        nodes = collections.defaultdict(object)
        members = collections.defaultdict(object)
        supportNodes = []
        nonRemovable = [] #list of member_ID string labels
        floors = []
        beamToLevels = collections.defaultdict(list)

        SM = analysis.SM
        SM.File.Save()
        SM.SetModelIsLocked(False)
        all_members = sorted(list(SM.FrameObj.GetNameList()[1]))
        all_nodes = sorted(list(SM.PointObj.GetNameList()[1]))

        col_locations = []

        K = config.K
        tau = config.tau
        roof_z = 0
        for node_ID in all_nodes:
            [U1, U2, U3, R1 ,R2 ,R3] = list(SM.PointObj.GetRestraint(node_ID)[0])
            x = np.round(float(SM.PointObj.GetCoordCartesian(node_ID)[0]) * 1000.0)/1000.0
            y = np.round(float(SM.PointObj.GetCoordCartesian(node_ID)[1]) * 1000.0)/1000.0
            z = np.round(float(SM.PointObj.GetCoordCartesian(node_ID)[2]) * 1000.0)/1000.0
            if z > roof_z:
                roof_z = z

            if z not in floors:
                floors.append(z)
            nodes[node_ID] = Node(node_ID, x, y, z, U1, U2, U3, R1, R2, R3)
            if U1 and U2 and U3:
                supportNodes.append(node_ID)
                SM.PointObj.SetGroupAssign(node_ID, "SUPPORTNODES")

        for member_ID in all_members:
            [PI, V2I, V3I, TI, M2I, M3I], [PJ, V2J, V3J, TJ, M2J, M3J] = SM.FrameObj.GetReleases(member_ID)[0], SM.FrameObj.GetReleases(member_ID)[1]
            section = SM.FrameObj.GetSection(member_ID)[0]
            if section == 'DUMMY' or section == 'None': #fictitious sections
                continue
            start_node, end_node = SM.FrameObj.GetPoints(member_ID)[0], SM.FrameObj.GetPoints(member_ID)[1]
            x1, y1, z1 = nodes[start_node].x, nodes[start_node].y, nodes[start_node].z
            x2, y2, z2 = nodes[end_node].x, nodes[end_node].y, nodes[end_node].z
            L = self.distance(x1, y1, z1, x2, y2, z2)

            member_ID = self.ensureNomenclature(member_ID, x1, y1, z1, x2, y2, z2, SM, config, roof_z)
            section_type = self.determineSectionType(section)
            if config.units == 'metric':
                E = config.E_metric
                G = config.G_metric
                Fy = config.Fy_metric[section_type]
            else:
                E = config.E_imperial
                G = config.G_imperial
                Fy = config.Fy_imperial[section_type]

            members[member_ID] = Member(member_ID, nodes[start_node], nodes[end_node], section, PI, V2I, V3I, TI, M2I, M3I, PJ, V2J, V3J, 
                TJ, M2J, M3J, L, section_type, Fy, E, K, tau, G)
            if z1 == roof_z and z2 == roof_z:
                members[member_ID].isRoof = True

        stories = {} # level to z match
        for i, floor in enumerate(sorted(floors)):
            stories[floor] = i
            beamToLevels[i] = list(filter(lambda x: 'BE' in members[x].ID and members[x].start_node.z == members[x].end_node.z == floor, members))

        # determine Beff, SAP group and deck direction
        self.nodeToElementMap = self.updateNodeToElementMap(nodes, members)
        self.findMemberCentroids(nodes, members)
        frames = []
        composites = []
        noncomposites = []
        criticalNodes = set()
        for member_ID in members:
            SM.FrameObj.SetGroupAssign(member_ID, "COMPOSITE_GRAVITY", Remove = True)
            SM.FrameObj.SetGroupAssign(member_ID, "NONCOMPOSITE_GRAVITY", Remove = True)
            SM.FrameObj.SetGroupAssign(member_ID, "FRAMES", Remove = True)

            member = members[member_ID]
            if self.isFrame(member_ID, nodes, members):
                frames.append(member_ID)
                SM.FrameObj.SetGroupAssign(member_ID, "FRAMES") # moment frame beams and columns
                member.group = 'FRAMES'
                if member.start_node.ID not in supportNodes:
                    criticalNodes.add(member.start_node.ID)
                if member.end_node.ID not in supportNodes:
                    criticalNodes.add(member.end_node.ID)
            elif 'BE' in member_ID :
                composites.append(member_ID)
                SM.FrameObj.SetGroupAssign(member_ID, "COMPOSITE_GRAVITY") # composite and non-composite floor beams
                member.group = 'COMPOSITE_GRAVITY'
                member.actions = config.actions
                if 'NC' in member_ID or (not config.composite_roof and member.isRoof):
                    member.actions = ['none']
            else:
                noncomposites.append(member_ID)
                SM.FrameObj.SetGroupAssign(member_ID, "NONCOMPOSITE_GRAVITY") # non-composite gravity columns
                member.group = 'NONCOMPOSITE_GRAVITY'
                if 'CO' in member_ID:
                    if (member.start_node.x, member.start_node.y) not in col_locations:
                        col_locations.append((member.start_node.x, member.start_node.y))

            if 'BE' in member_ID:
                member.Beff, member.trib_width = self.determineBeff(config, member_ID, nodes, members, stories, beamToLevels)
                member.gravityLoads = self.retrieveGravityLoads(member_ID, members, SM)

        beam_pairs = self.findVerticallyAlignedBeams(members, nodes, frames, beamToLevels) # used for beam sizing constraints
        interstoryDependencies = None
        if config.sizing_mode == 'interstory':
            interstoryDependencies = self.assembleNodePairs(nodes, stories, criticalNodes)

        memberGroups = {'composites':composites, 'noncomposites':noncomposites, 'frames':frames}
        return nodes, supportNodes, criticalNodes, members, nonRemovable, memberGroups, interstoryDependencies, beam_pairs, col_locations

    def findIntersectingBraces(self, nodes, members):
        """Identify braces that share a common centroid, indicating they intersect mid-span.

        Groups members by their centroid coordinates (encoded as a string key).
        Members that share a centroid with at least one other member are considered
        intersecting -- typical of X-brace configurations.

        Args:
            nodes: Dictionary of node_ID -> Node objects.
            members: Dictionary of member_ID -> Member objects.

        Returns:
            defaultdict mapping each intersecting member_ID to the list of all
            member_IDs sharing the same centroid.
        """
        memberCentroids = collections.defaultdict(list)
        for member_ID in list(members.keys()):
            centroid = members[member_ID].centroid
            centroid_encoding = str(centroid[0]) + str(centroid[1]) + str(centroid[2])
            memberCentroids[centroid_encoding].append(member_ID)

        intersectingBraces = collections.defaultdict(str)
        for c in memberCentroids:
            if len(memberCentroids[c]) > 1:
                for member_ID in memberCentroids[c]:
                    intersectingBraces[member_ID] = memberCentroids[c]
        return intersectingBraces

    def determineBeamStaticSchemeLoads(self, analysis, config, structure, groups = ['FRAMES', 'COMPOSITE_GRAVITY', 'NONCOMPOSITE_GRAVITY'], combos = None):
        """Run the analysis and determine static scheme, point loads, and beam reactions for every member.

        Executes a SAP/ETABS analysis, then for each member: extracts any concentrated
        point loads from load patterns, determines the number of internal spans from
        joint stations (multi-span girders have interior joints from filler beam
        connections), computes end-shear beam reactions at each interior joint, and
        classifies beams as filler beams or girders based on deck direction alignment.
        Also builds the parent-girder / offspring-beam hierarchy used to sequence
        the composite design order.

        Args:
            analysis: Analysis wrapper providing the SAP2000/ETABS API handle and run method.
            config: Configuration object with deck_direction and dimensionality.
            structure: Structure object containing nodes, members, and group lists.
            groups: List of SAP group names to include in the analysis run.
            combos: Optional list of load combinations; passed through to analysis.run().
        """
        SM = analysis.SM
        members = structure.members
        nodes = structure.nodes
        nodeToElementMap = self.nodeToElementMap
        # in order to retrieve the element stations, we only need one load combination
        analysis.run(self, config, structure, groups, combos)
        SM.Results.Setup.SetCaseSelectedForOutput('DEAD')
        SM.Results.Setup.SetCaseSelectedForOutput('LIVE')
        SM.Results.Setup.SetCaseSelectedForOutput('RLIVE')
        SM.Results.Setup.SetCaseSelectedForOutput('Construction')

        # Keeps track of sizing order for composite floor system
        structure.filler_beams = []
        structure.girders = []
        structure.beamParentGirders = collections.defaultdict(list)
        structure.girderOffspringBeams = collections.defaultdict(list)

        for member_ID in members:
            member = members[member_ID]
            L = member.L
            # member has to be either X-aligned or Y-aligned
            assert (member.start_node.y == member.end_node.y) or (member.start_node.x == member.end_node.x), 'ERROR: member not X or Y -aligned'

            try:
                member.pointLoads = []
                pointLoads = SM.FrameObj.GetLoadPoint(member_ID)
                P = collections.defaultdict(float)
                for i, pattern in enumerate(pointLoads[2]):
                    loadType = SM.LoadPatterns.GetLoadType(pattern)[0]
                    l = pointLoads[7][i]
                    P['DEAD'] = P['LIVE'] = P['RLIVE'] = P['Construction'] = 0.0
                    if loadType == 1:
                        P['DEAD'] = abs(pointLoads[8][i])
                    elif loadType == 3:
                        P['LIVE'] = abs(pointLoads[8][i])
                    elif loadType == 4:
                        P['RLIVE'] = abs(pointLoads[8][i])
                    elif loadType == 39:
                        P['Construction'] = abs(pointLoads[8][i])
                    else:
                        raise ValueError('Undefined load pattern type')
                    member.pointLoads.append((l, P))
            except (IndexError, TypeError, AttributeError):
                member.pointLoads = []
                
            
            Xaligned = (member.start_node.y == member.end_node.y)
            vertical = np.round(abs(member.start_node.z - member.end_node.z)) == np.round(L) or 'CO' in member_ID

            if vertical:
                joints = sorted(list(set(SM.Results.FrameJointForce(member_ID, 0)[3])), key = lambda a: nodes[a].z)
            elif Xaligned:
                joints = sorted(list(set(SM.Results.FrameJointForce(member_ID, 0)[3])), key = lambda a: nodes[a].x)
            else:
                joints = sorted(list(set(SM.Results.FrameJointForce(member_ID, 0)[3])), key = lambda a: nodes[a].y)

            numSpans = len(joints) - 1
            assert numSpans > 0, 'ERROR: cannot have 0-span girders'

            member.staticScheme = '{}-span'.format(numSpans)
            beamReactions = []

            extremityBeams = [ele for ele in nodeToElementMap[joints[0]] if 'BE' in ele and ele != member_ID and sum(structure.members[ele].unitVector*structure.members[member_ID].unitVector) == 0.0] 
            extremityBeams += [ele for ele in nodeToElementMap[joints[-1]] if 'BE' in ele and ele != member_ID and sum(structure.members[ele].unitVector*structure.members[member_ID].unitVector) == 0.0]
            intersectingCols = [ele for ele in nodeToElementMap[joints[-1]] if 'CO' in ele and ele != member_ID]
            intersectingCols += [ele for ele in nodeToElementMap[joints[-1]] if 'CO' in ele and ele != member_ID]
            for i in range(1, numSpans):
                interiorJoint = joints[i]
                incidentBeams = [ele for ele in nodeToElementMap[interiorJoint] if 'BE' in ele and ele != member_ID]
                incidentColumns = [ele for ele in nodeToElementMap[interiorJoint] if 'CO' in ele and ele != member_ID]
                intersectingCols += incidentColumns

                # end shear from the filler beams and columns under the girder
                P = collections.defaultdict(float)
                for beam in incidentBeams:
                    joint_indeces = np.where(np.array(SM.Results.FrameJointForce(beam, 0)[3]) == interiorJoint)
                    for index in joint_indeces[0]:
                        case = SM.Results.FrameJointForce(beam, 0)[4][index]
                        P[case] += np.around(SM.Results.FrameJointForce(beam, 0)[9][index], 0)

                for column in incidentColumns:
                    joint_indeces = np.where(np.array(SM.Results.FrameJointForce(column, 0)[3]) == interiorJoint)
                    for index in joint_indeces[0]:
                        case = SM.Results.FrameJointForce(column, 0)[4][index]
                        P[case] += np.around(SM.Results.FrameJointForce(column, 0)[9][index], 0)

                prevJoint = joints[i - 1]
                x1, y1, z1 = nodes[interiorJoint].x, nodes[interiorJoint].y, nodes[interiorJoint].z
                x2, y2, z2 = nodes[prevJoint].x, nodes[prevJoint].y, nodes[prevJoint].z
                l = self.distance(x1, y1, z1, x2, y2, z2)
                beamReactions.append((l, P, incidentBeams))
                for beam in incidentBeams + extremityBeams:
                    if member_ID not in structure.beamParentGirders[beam] and 'BE' in member_ID and len(intersectingCols) > 0:
                        structure.beamParentGirders[beam].append(member_ID)

            assert len(beamReactions) == len(joints) - 2, 'ERROR: some beam-girder connections were lost, need finer station output discretization'
            for reaction in beamReactions:
                if 'BE' in member_ID and member_ID not in structure.frames:
                    assert ('DEAD' in reaction[1] and ('LIVE' in reaction[1] or 'RLIVE' in reaction[1]) and 'Construction' in reaction[1]), 'Error: beam reaction missing one of DEAD, LIVE, or Construction point loads'
            member.beamReactions = beamReactions


            if 'BE' in member_ID:
                if Xaligned and config.deck_direction == 'X':
                    member.parallel = True
                    structure.girders.append(member_ID)
                else:
                    member.parallel = False
                    structure.filler_beams.append(member_ID)

        for beam in structure.beamParentGirders:
            girders = structure.beamParentGirders[beam]
            for girder in girders:
                structure.girderOffspringBeams[girder].append(beam)

        assert len(structure.composites) <= len(structure.girders) + len(structure.filler_beams), 'ERROR: sum of girders and filler beams does not equal totao composite count'


    def determineEffectiveLengths(self, config, structure):
        """Calculate effective unbraced lengths (Lx, Ly) for all members based on span configuration.

        For 2D beams, the effective length equals the member length divided by the
        bracing spacing. For multi-span members, the effective length is the longest
        sub-span between interior joints. Single-span members use their full length.
        Frame members have their effective lengths computed separately elsewhere to
        account for continuity conditions.

        Args:
            config: Configuration object with dimensionality and bracing_spacing.
            structure: Structure object with members dictionary.
        """
        members = structure.members
        for member_ID in members:
            member = members[member_ID]
            L = member.L
            if config.dimensionality == 2 and 'BE' in member_ID:
                member.Lx  = member.Ly = L/config.bracing_spacing
            else:
                numSpans = int(member.staticScheme[0])
                # the effective length for frames is computed separately and accounts for continuity buckets (?)
                if numSpans == 1:
                    member.Lx = member.Ly = L
                else:
                    l = [R[0] for R in member.beamReactions]
                    l.append(L - sum(l))
                    member.Ly = member.Lx = max(l)

    def determineKLL(self, members):
        """Assign ASCE 7 live load element factor KLL based on member type.

        Beams (BE) receive KLL = 2.0 and columns (CO) receive KLL = 4.0, per
        ASCE 7 Table 4.7-1, for use in live load reduction calculations.

        Args:
            members: Dictionary of member_ID -> Member objects (modified in place).
        """
        for member_ID in members:
            if 'BE' in member_ID:
                members[member_ID].Kll = 2.0
            elif 'CO' in member_ID:
                members[member_ID].Kll = 4.0


    def updateCompositeFrameStiffness(self, sec_info, config, members):
        """Compute effective composite moment of inertia for moment frame beams across all W-sections.

        For each member and each candidate W-section, calculates a composite Ix using
        a simplified lower-bound approach that averages the composite and bare-steel
        inertias (per AISC Design Guide 8 recommendations), capped at 1.25 times the
        bare-steel Ix. Non-frame beams or non-composite-frame configurations simply
        store the bare-steel Ix.

        Args:
            sec_info: Section catalog dictionary (only the 'W' sub-dict is used).
            config: Configuration object with composite_frames flag, concrete properties
                    (fpc, Wc, Yc, hr), and unit system.
            members: Dictionary of member_ID -> Member objects (modified in place).
        """
        if config.units == 'imperial':
            E = config.E_imperial
        else:
            E = config.E_metric

        sec_info = sec_info['W']
        for member_ID in members:
            member = members[member_ID]
        
            member.composite_frame_Ix = collections.defaultdict(list)
            for sec in sec_info:
                Ix = sec_info[sec]['Ix']
                h = sec_info[sec]['d']
                A = sec_info[sec]['A']
                beff = member.Beff
                if config.composite_frames and 'BE' in member_ID and member.group == 'FRAMES':
                    Ec = (config.fpc * (config.Wc)**1.5 * config.fpc**0.5)**0.5 * 1000.0
                    n = E / Ec
                    hr = config.hr
                    Yc = config.Yc

                    Ix_c = 0.5*(A*(Yc+2*hr+h)**2 / (4*(1+n*A/(beff*Yc))) + beff*Yc**3/(12*n) + Ix) + 0.5*Ix
                    Ix_c = min(Ix_c, 1.25*Ix)

                    assert Ix_c >= Ix, 'Composite inertia is lower than non-composite inertia'
                    member.composite_frame_Ix[sec] = [Ix_c, Ix_c/Ix]
                else:
                    member.composite_frame_Ix[sec] = [Ix, 1.0]



    def loadStructure(self, config, analysis, mode='opt'):
        """Load or initialize the full structural model from a SAP/ETABS file or a saved checkpoint.

        When no checkpoint is specified, copies the source model, opens it in the analysis
        engine, reads section catalogs, parses all nodes and members, runs an initial
        analysis to determine static schemes and beam reactions, and computes effective
        lengths, KLL factors, and composite frame stiffnesses. When a checkpoint exists,
        deserializes the saved state and re-attaches the analysis engine.

        Args:
            config: Configuration object with all paths, design flags, and material data.
            analysis: Analysis wrapper for SAP2000/ETABS initialization and execution.
            mode: 'opt' for optimization (uses project catalog), 'eval' for evaluation
                  (uses full default catalog).

        Returns:
            Tuple of (structure, coster) ready for optimization or evaluation.
        """

        # when checkpoint is None a new SAP model is loaded for eval or new optimization
        if config.checkpoint is None:
            print ('\nNo checkpoint loaded - initializing')

            path = self.copySAPModel(config.origin_path, config.destination_path)
            analysis.initialize(config, path)
            sec_info = self.readSectionData(config, mode)
            nodes, groundNodes, criticalNodes, members, nonRemovable, memberGroups, interstoryDependencies, beam_pairs, col_locations = self.initializeNodesAndElements(config, analysis)
            intersectingBraces = self.findIntersectingBraces(nodes, members)
            structure = Structure(config, sec_info, nodes, groundNodes, criticalNodes, members, memberGroups, beam_pairs, col_locations, intersectingBraces, interstoryDependencies, nonRemovable)
            coster = Coster(config, sec_info)

            self.determineBeamStaticSchemeLoads(analysis, config, structure)

            self.determineEffectiveLengths(config, structure)
            self.determineKLL(members)
            self.updateCompositeFrameStiffness(sec_info, config, members)
        else:
            print ('\nLoading checkpoint # ', config.checkpoint)
            origin = './checkpoints/' + config.checkpoint + '/'
            structure, coster, topology_iteration = self.loadCheckpoint(origin)
            self.topology_iteration = topology_iteration
            path = self.copySAPModel(origin, config.destination_path)
            analysis.initialize(config, path)
        return structure, coster

    def debugInfo(self, structure):
        """Compile member-level debug information into a pandas DataFrame.

        Collects member IDs, start/end nodes, fitness values, costs, and demand-to-capacity
        (strength) ratios for every member in the structure.

        Args:
            structure: Structure object containing the members dictionary.

        Returns:
            DataFrame indexed by member_ID with columns: start_node, end_node, FV, cost, DC.
        """
        IDs = []
        starts = []
        ends = []
        FVs = []
        costs = []
        DCs = []
        for member_ID in structure.members:
            member = structure.members[member_ID]
            IDs.append(member_ID)
            starts.append(member.start_node.ID)
            ends.append(member.end_node.ID)
            FVs.append(member.fv)
            costs.append(member.cost)
            DCs.append(member.strengthRatio)
        info = pd.DataFrame({"member_ID":IDs, "start_node":starts, "end_node":ends, "FV":FVs, "cost":costs, "DC":DCs}).set_index("member_ID")
        return info

    def displaySizeInfo(self, analysis, structure):
        """Rename composite beam members in the SAP model to display stud count and camber.

        Appends the number of shear studs and the camber value to each composite beam's
        label in the SAP/ETABS model for visual inspection. Frame and non-composite
        members are skipped.

        Args:
            analysis: Analysis wrapper providing the SAP2000/ETABS API handle.
            structure: Structure object with config, members, frames, and noncomposites.
        """
        SM = analysis.SM
        SM.SetModelIsLocked(False)
        for member_ID in structure.members:
            if member_ID in structure.frames or member_ID in structure.noncomposites:
                continue
            elif structure.config.size_composite:
                design = structure.members[member_ID].compositeDesign
                section = design[0][0]
                camber = design[0][2]
                singles = design[0][4]
                doubles = design[0][5]
                new_name = "{} - [{}] <{}>".format(member_ID.split(' - ')[0], int(singles + doubles), camber)
                SM.FrameObj.ChangeName(member_ID, new_name)

        SM.File.Save()


    def updateDesignSummary(self, config, structure, parameters, mode = None):
        """Aggregate and store design summary statistics for all active member groups.

        Iterates over composite beams, non-composite members, moment frame members,
        and connections (if their respective sizing flags are enabled), tallying section
        counts, composite action types, camber values, stud configurations, degree of
        composite action, splice counts, failure modes, and connection hardware takeoffs.
        Results are appended to the corresponding accumulator lists on this Utility
        instance for later serialization and plotting.

        Args:
            config: Configuration object with sizing flags (size_composite,
                    size_nonComposite, size_frames, size_connections) and composite_frames.
            structure: Structure object with members, nodes, group lists, and splice counts.
            parameters: Parametric study parameter set associated with this design iteration.
            mode: 'eval' to force processing all groups regardless of sizing flags;
                  None for normal optimization mode.
        """
        members = structure.members
        nodes = structure.nodes     
        if (config.size_composite and len(structure.composites) != 0) or mode == 'eval':
            print('\t COMPOSITE DESIGN INFO')
            design_sections = collections.defaultdict(int)
            design_actions = collections.defaultdict(int)
            design_cambers = collections.defaultdict(int)
            design_studs = collections.defaultdict(int)
            design_degs = collections.defaultdict(int)
            design_failures = collections.defaultdict(int)

            if mode is None:
                design_failures['Mc'] = design_failures['Dc'] = design_failures['Mu'] = design_failures['Du'] = design_failures['no_space'] = design_failures['a0_g'] = design_failures['Vu']= 0
                for member_ID in structure.composites:
                    member = members[member_ID]
                    failures = structure.members[member_ID].compositeDesignFailures
                    for key in failures.keys():
                        design_failures[key] += failures[key]

            for member_ID in structure.composites:
                member = members[member_ID]
                design = member.compositeDesign[0] # [(section, action, camber, L, 0, 0)]
                design_sections[member.compositeDesign[0][0]] += 1
                design_actions[member.compositeDesign[0][1]] += 1
                design_cambers[member.compositeDesign[0][2]] += 1
                design_studs[(member.compositeDesign[0][4], member.compositeDesign[0][5])] += 1
                design_degs[member.compositeDesign[0][6]] += 1


            self.composite_design_sections.append(design_sections)
            self.composite_design_actions.append(design_actions)
            self.composite_design_cambers.append(design_cambers)
            self.composite_design_studs.append(design_studs)
            self.composite_design_degs.append(design_degs)
            self.composite_design_failures.append(design_failures)
            self.composite_design_parameters.append(parameters)


        if (config.size_nonComposite and len(structure.noncomposites) != 0) or mode == 'eval':
            print('\t NON COMPOSITE DESIGN INFO')
            sections = collections.defaultdict(int)
            
            for member_ID in structure.noncomposites:
                member = members[member_ID]
                sections[member.design[0]] += 1

            self.noncomposite_design_parameters.append(parameters)
            self.noncomposite_design_sections.append(sections)
            self.noncomposite_design_splices.append(structure.noncomposite_n_splices)

        if (config.size_frames and len(structure.frames) != 0) or mode == 'eval':
            print('\t FRAME DESIGN INFO')
            
            if mode is None:
                self.frame_algorithm_summary.append(self.frame_algorithm_info)
            self.frame_algorithm_info = []

            frame_design_sections = collections.defaultdict(int)
            frame_design_studs = collections.defaultdict(int)
            
            for member_ID in structure.frames:
                member = members[member_ID]
                frame_design_sections[member.size] += 1
                if 'BE' in member_ID and config.composite_frames:
                    frame_design_studs[member.L/12*2] += 1

            self.frame_design_parameters.append(parameters)
            self.frame_design_sections.append(frame_design_sections)
            self.frame_design_studs.append(frame_design_studs)
            self.frame_design_splices.append(structure.frame_n_splices)

        if config.size_connections or mode == 'eval':

            shear_tab_plates = collections.defaultdict(int)
            shear_tab_welds = collections.defaultdict(int)
            shear_tab_bolts = collections.defaultdict(int)
            unique_shear_tab_b = collections.defaultdict(list)
            unique_shear_tab_p = collections.defaultdict(list)
            shear_tab_schedule = collections.defaultdict(list)

            RBS_plates = collections.defaultdict(int)
            RBS_welds = collections.defaultdict(int)
            RBS_bolts = collections.defaultdict(int)
            RBS_schedule = collections.defaultdict(list)
            RBS_cpdp = collections.defaultdict(list)
            for node in nodes:
                design = nodes[node].optimalConnectionDesign
                if design is None:
                    continue
                for connection in design:
                    solution = design[connection][0]
                    connection_type = solution[0]

                    if connection_type == 'baseplate':
                        continue


                    if connection_type == 'RBS':
                        RBS_col_sec = members[connection[3]].size

                        _, RBS_designs, (n_cp, t_cp, plate_w_cp, plate_h_cp), (w_cp, L_cp), (n_dp, t_dp, plate_h_dp, plate_w_dp), (w_dp, L_dp) = solution
                        if n_cp > 0:
                            RBS_cpdp['cp'].append(node)
                        if n_dp > 0:
                            RBS_cpdp['dp'].append(node)

                        if len(RBS_designs) == 1:
                            RBS_beam_sec = members[connection[1]].size
                            (a, b, c, R, nb, t_p, plate_h, plate_w, w_w1, w_w2, Lw, wf, Lf) = RBS_designs[0]

                            RBS_welds[('Shear Plate', 'Fillet', w_w1)] += Lw
                            RBS_welds[('Girder Web', 'CJP', w_w2)] += Lw
                            RBS_welds[('Girder Flange', 'CJP', wf)] += Lf

                            RBS_plates[('Web', np.round(plate_h), np.round(plate_w), t_p)] += 1

                            RBS_bolts[(nb)] += 1

                            RBS_schedule[RBS_beam_sec].append([a, b,c, R])

                        else:
                            RBS_beam_secs = [members[connection[1]].size, members[connection[2]].size]
                            (a1, b1, c1, R1, nb1, t_p1, plate_h1, plate_w1, w_11, w_21, Lw1, wf1, Lf1) = RBS_designs[0]
                            (a2, b2, c2, R2, nb2, t_p2, plate_h2, plate_w2, w_12, w_22, Lw2, wf2, Lf2) = RBS_designs[1]

                            RBS_welds[('Shear Plate', 'Fillet', w_11)] += Lw1
                            RBS_welds[('Girder Web', 'CJP', w_21)] += Lw1
                            RBS_welds[('Girder Flange', 'CJP', wf1)] += Lf1
                            RBS_welds[('Shear Plate', 'Fillet', w_12)] += Lw2
                            RBS_welds[('Girder Web', 'CJP', w_22)] += Lw2
                            RBS_welds[('Girder Flange', 'CJP', wf2)] += Lf2

                            RBS_plates[('Web', np.ceil(plate_h1), np.ceil(plate_w1), t_p1)] += 1
                            RBS_plates[('Web', np.ceil(plate_h2), np.ceil(plate_w2), t_p2)] += 1
                            RBS_bolts[(nb1 + nb2)] += 1
                            RBS_schedule[RBS_beam_secs[0]].append([a1, b1, c1, R1])
                            RBS_schedule[RBS_beam_secs[1]].append([a2, b2, c2, R2])
                        
                        RBS_welds[('Continuity', 'CJP', w_cp)] += L_cp
                        RBS_welds[('Doubler', 'CJP', w_dp)] += L_dp

                        RBS_plates[('Continuity', np.ceil(plate_h_cp), np.ceil(plate_w_cp), np.round(t_cp , 1))] += n_cp
                        RBS_plates[('Doubler', np.ceil(plate_h_dp), np.ceil(plate_w_dp), np.round(t_dp , 1))] += n_dp

                    else:

                        secondary_elm = connection[1]
                        id_pair = (node, secondary_elm)
                        secondary_size = (members[secondary_elm].size)[:3]
                        _, n_rows, n_cols, nb, (plate_w, plate_h, t, depth_ratio), (w, L), (n_sp, t_sp, w_sp, L_sp, plate_h_sp, plate_w_sp) = solution
   
                        unique_shear_tab_b[(n_rows, n_cols, nb)].append(id_pair)
                        unique_shear_tab_p[('Web', np.ceil(plate_h), np.ceil(plate_w), t)].append(id_pair)
                        if n_sp != 0:
                            unique_shear_tab_p[('Stiffener', plate_h_sp, plate_w_sp, t_sp)].append(id_pair)

                        shear_tab_plates[('Web', np.ceil(plate_h), np.ceil(plate_w), t)] += 1
                        shear_tab_plates[('Stiffener', np.ceil(plate_h_sp), np.ceil(plate_w_sp), t_sp)] += n_sp
                        shear_tab_welds[('Web', w)] += L
                        shear_tab_welds[('Stiffener', w_sp)] += L_sp
                        shear_tab_bolts[(n_rows, n_cols, nb)] += 1
                        shear_tab_schedule[secondary_size].append([nb, t, w, depth_ratio])


            self.unique_shear_tab_b.append(unique_shear_tab_b)
            self.unique_shear_tab_p.append(unique_shear_tab_p)
            self.shear_tab_plates.append(shear_tab_plates)
            self.shear_tab_welds.append(shear_tab_welds)
            self.shear_tab_bolts.append(shear_tab_bolts)
            self.shear_tab_schedule.append(shear_tab_schedule)

            self.RBS_schedule.append(RBS_schedule)
            self.RBS_plates.append(RBS_plates)
            self.RBS_bolts.append(RBS_bolts)
            self.RBS_welds.append(RBS_welds)
            self.RBS_cpdp.append(RBS_cpdp)




    def savePlotsAndTablesLocally(self, coster, structure, config, mode = None):
        """Serialize accumulated design and cost data to pickle files for plotting and post-processing.

        Writes separate pickle files for composite, non-composite, frame, and connection
        design groups into the parametric output directory. Each pickle contains the
        design info (sections, parameters, failures, etc.), cost info (summaries and
        full cost breakdowns), and the section catalog. In eval mode, outputs go to
        a separate eval subdirectory.

        Args:
            coster: Coster object with accumulated cost summaries and full cost data.
            structure: Structure object with group lists, section catalog, and connection failures.
            config: Configuration object with sizing flags.
            mode: 'eval' to write to the eval subdirectory; None for normal parametric output.
        """
        if mode == 'eval':
            path = './parametric/eval'
            structure.connection_failures = None
        else:
            path = './parametric'


        if (config.size_composite and len(structure.composites) != 0) or mode == 'eval':

            # Saving Plot Data
            compositeDesignInfo = {'params':self.composite_design_parameters, 'sections': self.composite_design_sections, 'actions': self.composite_design_actions, 
            'cambers': self.composite_design_cambers, 'studs': self.composite_design_studs, 'degs': self.composite_design_degs, 'failures': self.composite_design_failures}

            compositeCostInfo = {'cost_summary': coster.composite_cost_summary, 'composite_full_cost_data': coster.composite_full_cost_data}

            data = {'composite_design_info': compositeDesignInfo, 'composite_cost_info': compositeCostInfo, 'sec_info':structure.sec_info}
            with open(path + '/composite/compositePlotData.pkl', 'wb') as f:
                pickle.dump(data, f)

        if (config.size_nonComposite and len(structure.noncomposites) != 0) or mode == 'eval':

            # Saving Plot Data
            nonCompositeDesignInfo = {'params':self.noncomposite_design_parameters, 'sections': self.noncomposite_design_sections, 'splices': self.noncomposite_design_splices}
            nonCompositeCostInfo = {'cost_summary': coster.noncomposite_cost_summary, 'noncomposite_full_cost_data': coster.noncomposite_full_cost_data}

            data = {'noncomposite_design_info': nonCompositeDesignInfo, 'noncomposite_cost_info': nonCompositeCostInfo, 'sec_info':structure.sec_info}
            with open(path + '/noncomposite/nonCompositePlotData.pkl', 'wb') as f:
                pickle.dump(data, f)


        if (config.size_frames and len(structure.frames) != 0) or mode == 'eval':
            # Saving Plot Data
            frameDesignInfo = {'params':self.frame_design_parameters, 'algo': self.frame_algorithm_summary, 'sections': self.frame_design_sections, 'studs': self.frame_design_studs, 'splices': self.frame_design_splices}
            frameCostInfo = {'cost_summary': coster.frame_cost_summary, 'frame_full_cost_data': coster.frame_full_cost_data}

            data = {'frame_design_info': frameDesignInfo, 'frame_cost_info': frameCostInfo, 'sec_info':structure.sec_info}
            with open(path + '/frames/framePlotData.pkl', 'wb') as f:
                pickle.dump(data, f)

        if config.size_connections or mode == 'eval':
            connDesignInfo = {'params': None, 'failures': structure.connection_failures, 'unique_shear_tabs_b': self.unique_shear_tab_b, 'unique_shear_tabs_p': self.unique_shear_tab_p, 'RBS_schedule': self.RBS_schedule,'shear_tab_plates':self.shear_tab_plates, 'shear_tab_welds':self.shear_tab_welds, 'RBS_welds':self.RBS_welds, 'shear_tab_bolts':self.shear_tab_bolts, 'shear_tab_schedule':self.shear_tab_schedule, 'RBS_plates':self.RBS_plates, 'RBS_bolts':self.RBS_bolts, 'RBS_cpdp':self.RBS_cpdp}
            connCostInfo = {'cost_summary': coster.connection_cost_summary, 'connection_full_cost_data': coster.connection_full_cost_data}

            data = {'conn_design_info': connDesignInfo, 'conn_cost_info': connCostInfo, 'sec_info':structure.sec_info}
            with open(path + '/connections/connPlotData.pkl', 'wb') as f:
                pickle.dump(data, f)

