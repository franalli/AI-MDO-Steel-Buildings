import numpy as np
import collections
from scipy.optimize import minimize_scalar

class Member:
    """Represents a structural steel member (beam, column, or brace) in a building frame.

    Stores geometry, material properties, force demands, release conditions, and
    section properties. Provides methods for AISC 360 strength checks, composite
    and non-composite beam sizing, frame member sizing, and cost computation.

    Attributes:
        ID: Unique member identifier string (e.g., 'BE1', 'CO3').
        start_node: Node object at the I-end of the member.
        end_node: Node object at the J-end of the member.
        size: Current section designation string (e.g., 'W14X22').
        L: Member length in inches.
        section_type: Steel shape type ('W', 'C', 'L', 'ROUND', 'SQUARE').
        Fy: Yield stress in psi.
        E: Modulus of elasticity in psi.
        K: Effective length factor for buckling.
        tau: Stiffness reduction factor for inelastic buckling in frames.
        G: Shear modulus in psi.
        group: Member group classification ('COMPOSITE_GRAVITY', 'NONCOMPOSITE_GRAVITY', 'FRAMES').
        unitVector: Absolute direction cosines of the member axis.
    """

    def __init__(self, member_ID, start_node, end_node, size, PI, V2I, V3I, TI, M2I, M3I, PJ, V2J, V3J, TJ, M2J, M3J, L, section_type, Fy, E, K, tau, G):
        """Initialize a Member with geometry, end releases, material properties, and force demands.

        Args:
            member_ID: Unique identifier for this member.
            start_node: Node object at the I-end.
            end_node: Node object at the J-end.
            size: Section designation string.
            PI: Axial release flag at I-end.
            V2I: Major shear release flag at I-end.
            V3I: Minor shear release flag at I-end.
            TI: Torsion release flag at I-end.
            M2I: Minor moment release flag at I-end.
            M3I: Major moment release flag at I-end.
            PJ: Axial release flag at J-end.
            V2J: Major shear release flag at J-end.
            V3J: Minor shear release flag at J-end.
            TJ: Torsion release flag at J-end.
            M2J: Minor moment release flag at J-end.
            M3J: Major moment release flag at J-end.
            L: Member length in inches.
            section_type: Shape type ('W', 'C', 'L', 'ROUND', 'SQUARE').
            Fy: Yield stress in psi.
            E: Modulus of elasticity in psi.
            K: Effective length factor.
            tau: Inelastic stiffness reduction factor for frame stability.
            G: Shear modulus in psi.
        """

        def computeDirectionVector(self):
            """Compute the absolute unit direction vector of the member axis.

            Calculates the vector from start_node to end_node, normalizes it,
            and returns absolute values of the direction cosines.

            Returns:
                numpy array of absolute direction cosines [|cx|, |cy|, |cz|].
            """
            x1 = self.start_node.x
            x2 = self.end_node.x
            y1 = self.start_node.y
            y2 = self.end_node.y
            z1 = self.start_node.z
            z2 = self.end_node.z
            compX = float(np.around(x1 - x2, 1))
            compY = float(np.around(y1 - y2, 1))
            compZ = float(np.around(z1 - z2, 1))
            norm = np.linalg.norm([compX, compY, compZ], ord=2, keepdims=False)
            return np.abs([compX, compY, compZ]) / norm
        self.ID = member_ID
        self.start_node = start_node
        self.end_node = end_node
        self.size = size
        self.PI = PI
        self.V2I = V2I
        self.V3I = V3I
        self.TI = TI
        self.M2I = M2I
        self.M3I = M3I
        self.PJ = PJ
        self.V2J = V2J
        self.V3J = V3J
        self.TJ = TJ
        self.M2J = M2J
        self.M3J = M3J
        self.Cb = 1.5 #LTB factor correction
        self.Fy = Fy
        self.E = E
        self.K = K
        self.tau = tau
        self.G = G
        self.Pc = 0 # used for RBS calculations
        self.L = float(L)
        self.Lx = None # Bracing against sway in the strong X axis (note: different logic for beams and cols)
        self.Ly = None # Bracing against sway in the weak Y axis (note: different logic for beams and cols)
        self.section_type = str(section_type)
        self.weightCost = 0
        self.connectionCost = 0
        self.rankingCost = 0
        self.centroid = None
        self.group = None
        self.Beff = None
        self.parallel = False # relative deck direction
        self.gravityLoads = None
        self.compositeDesign = None
        self.nonCompositeDesign = None
        self.staticScheme = None
        self.beamReactions = None
        self.actions = None #initialize the range of possible composite actions
        self.Kll = 1.0
        self.isRoof = False
        self.unitVector = computeDirectionVector(self)

    def assignMaximumSize(self, structure, sec_info, isFrame = False):
        """Assign the largest available section size to this member.

        Looks up the section database for this member's section_type and sets
        self.size to the last (largest) entry. Used to initialize members at
        maximum capacity before optimization reduces them.

        Args:
            structure: The parent Structure object.
            sec_info: Dictionary of section databases keyed by section type.
            isFrame: Whether this member belongs to a lateral frame (unused).
        """
        section_type = self.section_type
        if section_type == 'W':
            sections = sec_info['W']
        elif section_type == 'ROUND':
            sections = sec_info['ROUND']
        elif section_type == 'SQUARE':
            sections = sec_info['SQUARE']
        elif section_type == 'C':
            sections = sec_info['C']
        elif section_type == 'L':
            sections = sec_info['L']

        self.size = list(sections.keys())[-1]

    def fixReleases(self):
        """Set all force release flags to False (fully fixed at both ends)."""
        self.PI = self. PJ = self.V2I = self.V3I = self.V2J = self.V3J = self.TI = self.TJ = self.M2I = self.M3I = self.M2J = self.M3J = False

    def releaseMoments(self):
        """Release all moment degrees of freedom at both ends (pinned connections)."""
        self.M2I = self.M3I = self.M2J = self.M3J = True

    def updateGoverningForces(self, P, V2, V3, T, M2, minM3, maxM3, ratio, combo):
        """Store the governing force demands and corresponding strength ratio and load combo.

        Args:
            P: Governing axial force demand.
            V2: Governing major-axis shear demand.
            V3: Governing minor-axis shear demand.
            T: Governing torsion demand.
            M2: Governing minor-axis moment demand.
            minM3: Minimum major-axis moment (negative bending).
            maxM3: Maximum major-axis moment (positive bending).
            ratio: Demand-to-capacity ratio for the governing combination.
            combo: Name of the governing load combination.
        """
        self.maxP = P
        self.maxV2 = V2
        self.maxV3 = V3
        self.maxT = T
        self.maxM2 = M2
        self.minM3 = minM3
        self.maxM3 = maxM3
        self.strengthRatio = ratio
        self.strengthCombo = combo

    def printGoverningForces(self):
        """Print the governing axial, shear, and moment force demands to stdout."""
        print ('P:', self.maxP)
        print ('V2:', self.maxV2)
        print ('V3:', self.maxV3)
        print ('M2:', self.maxM2)
        print ('minM3:', self.minM3)
        print ('maxM3:', self.maxM3)

    def reduceLiveLoads(self, config, L0):
        """Apply live load reduction per ASCE 7 tributary area method.

        Reduces the unreduced live load L0 based on the influence area
        (Kll * At). The reduced load is capped at no less than 50% of
        the unreduced load per code requirements.

        Args:
            config: Configuration object with design parameters.
            L0: Unreduced live load intensity (lb/in).

        Returns:
            Reduced (or unreduced) live load intensity (lb/in).
        """
        At = self.trib_width * self.L / 144.0 #ft2
        Kll = self.Kll
        load = L0
        if Kll*At >= 400:
            L = L0 *(0.25 + 15.0/(Kll*At)**0.5)
            if abs(L) >= 0.5*abs(L0):
                load = L
        return load


    def deriveBeamVerticalDeflectionsAndMoments(self, config, sec, numSpans, E, L, Is):
        """Compute vertical deflections and factored moments for different beam span configurations.

        Handles simple spans (numSpans=1), two-point-load spans (numSpans=3 with
        exact closed-form), and general multi-point-load cases via superposition.
        Accounts for construction loads, dead loads, and reduced live loads with
        LRFD load combinations. Deflections are returned unnormalized (divided by
        moment of inertia elsewhere) except for construction deflection.

        Note: the abs on gravity loads ensures the downward direction is positive.

        Args:
            config: Configuration object with load factors and slab parameters.
            sec: Section designation string (used indirectly via gravityLoads).
            numSpans: Number of spans encoding the static scheme (1=simple, 3=two-point exact).
            E: Modulus of elasticity in psi.
            L: Beam span length in inches.
            Is: Moment of inertia of the steel section alone (in^4).

        Returns:
            Tuple of (wd, wll, d_cuf, d_ll_unnormalized, d_dl_unnormalized, Mu_c, Mu, Vu):
                wd: Unfactored dead load intensity (lb/in).
                wll: Unfactored live load intensity including reduction (lb/in).
                d_cuf: Unfactored construction deflection (in).
                d_ll_unnormalized: Live load deflection times I (in * in^4).
                d_dl_unnormalized: Dead load deflection times I (in * in^4).
                Mu_c: Factored construction moment (lb-in).
                Mu: Factored ultimate moment (lb-in).
                Vu: Factored ultimate shear (lb).
        """
        slab_scale_factor = (config.Yc / 5.5) **0.5 # construction loads assume a slab depth of 4.5in
        concrete_weight_factor = (config.Wc / 145.0) **0.5
        wcuf = self.gravityLoads['construction'] *slab_scale_factor * concrete_weight_factor #lb/in unfactored loads during construction
        wd = self.gravityLoads['dead'] * slab_scale_factor * concrete_weight_factor

        wll = self.gravityLoads['live'] + abs(self.reduceLiveLoads(config, self.gravityLoads['rlive'])) #lb/in unfactored live loads after construction
        wcf = config.construction_load_factor * wcuf  #lb/in factored loads during construction
        wu = max(1.2 * wd + 1.6 * wll, 1.4 * wd) #lb/in factored loads after construction
        
        numberPointLoads = len(self.pointLoads)
        if numSpans == 1 and numberPointLoads == 0: # no point loads
            d_cuf = 5 * wcuf * L**4 / (384.0 * E * Is) # in
            Mu_c = wcf * L**2 / 8.0 # lb-in
            Mu = wu * L**2 / 8.0 # lb-in
            Vu = max(wcf, wu) * L / 2.0
            d_dl_unnormalized = (5.0 * wd * L**4) / (384.0 * E)
            d_ll_unnormalized = (5.0 * wll * L**4) / (384.0 * E)

        # exact solution
        elif numSpans == 3 and numberPointLoads == 0:
            a = self.beamReactions[0][0]
            b = L - a
            c = a + self.beamReactions[1][0]
            d = L - c
            P1_cuf = self.beamReactions[0][1]['Construction']
            P1_c = config.construction_load_factor * P1_cuf

            P1_ll = self.beamReactions[0][1]['LIVE'] + self.reduceLiveLoads(config, self.beamReactions[0][1]['RLIVE'])
            P1_u = max(1.2*self.beamReactions[0][1]['DEAD'] + 1.6*P1_ll, 1.4*self.beamReactions[0][1]['DEAD'])
            P1_dl = self.beamReactions[0][1]['DEAD']

            P2_cuf = self.beamReactions[1][1]['Construction']
            P2_c = config.construction_load_factor * P2_cuf
            P2_ll = self.beamReactions[1][1]['LIVE'] + self.reduceLiveLoads(config, self.beamReactions[1][1]['RLIVE'])
            P2_u = max(1.2*self.beamReactions[1][1]['DEAD'] + 1.6*P2_ll, 1.4*self.beamReactions[1][1]['DEAD'])
            P2_dl = self.beamReactions[1][1]['DEAD']

            def M_c(x):
                """Negated factored construction moment as a function of position x along span.

                Negated so that scipy minimize_scalar finds the maximum moment.
                """
                return -(wcf*L*x/2.0 - 0.5*wcf*x**2 + P1_c*a - P1_c*a*x/L + P2_c*d*x/L)
            Mu_c = -np.round(M_c(minimize_scalar(M_c, bounds = (a, c), method = 'bounded').x))

            def M_u(x):
                """Negated factored ultimate moment as a function of position x along span.

                Negated so that scipy minimize_scalar finds the maximum moment.
                """
                return -(wu*L*x/2.0 - 0.5*wu*x**2 + P1_u*a - P1_u*a*x/L + P2_u*d*x/L)
            Mu = -np.round(M_u(minimize_scalar(M_u, bounds = (a, c), method = 'bounded').x))

            Vu = max(wcf, wu) * L / 2.0 + max((P1_u*(L-a) + P1_u*d)/L, (P1_u*a + P2_u*(L-d))/L)

            def delta_cuf_fn(x):
                """Negated unfactored construction deflection at position x (two-point-load exact solution).

                Combines uniform load and two concentrated load deflection terms.
                Negated for minimization to find maximum deflection.
                """
                return -( (-wcuf*L*x**3 /12.0 + wcuf*x**4/24.0 + wcuf*L**3*x/24.0)/(E*Is) + P1_cuf*a*(L-x)*(2.0*L*x - x**2 - a**2)/(6.0*E*Is*L)
                    + P2_cuf*d*x*(L**2 - d**2 - x**2)/(6.0*E*Is*L) )
            d_cuf = -np.round(delta_cuf_fn(minimize_scalar(delta_cuf_fn, bounds = (0, L), method = 'bounded').x), 4)

            def delta_ll_fn(x):
                """Negated unnormalized live load deflection at position x (not divided by I).

                Uses exact two-point-load beam deflection formula with uniform live load.
                Negated for minimization to find maximum deflection.
                """
                return -((-wll*L*x**3 /12.0 + wll*x**4/24.0 + wll*L**3*x/24.0)/(E) + P1_ll*a*(L-x)*(2.0*L*x - x**2 - a**2)/(6.0*E*L)
                    + P2_ll*d*x*(L**2 - d**2 - x**2)/(6.0*E*L))
            d_ll_unnormalized = -np.round(delta_ll_fn(minimize_scalar(delta_ll_fn, bounds = (0, L), method = 'bounded').x), 4)

            def delta_dl_fn(x):
                """Negated unnormalized dead load deflection at position x (not divided by I).

                Uses exact two-point-load beam deflection formula with uniform dead load.
                Negated for minimization to find maximum deflection.
                """
                return -((-wd*L*x**3 /12.0 + wd*x**4/24.0 + wd*L**3*x/24.0)/(E) + P1_dl*a*(L-x)*(2.0*L*x - x**2 - a**2)/(6.0*E*L)
                    + P2_dl*d*x*(L**2 - d**2 - x**2)/(6.0*E*L))
            d_dl_unnormalized = -np.round(delta_dl_fn(minimize_scalar(delta_dl_fn, bounds = (0, L), method = 'bounded').x), 4)

        else:
            a = 0
            # uniform load effects
            d_cuf = 5 * wcuf * L**4 / (384.0 * E * Is)
            Mu_c = wcf * L**2 / 8.0 #lb-in
            Mu = wu * L**2 / 8.0 #lb-in
            Vu = max(wcf, wu) * L / 2.0
            d_ll_unnormalized = 5 * wll * L**4 / (384.0 * E)
            d_dl_unnormalized = 5 * wd * L**4 / (384.0 * E)
            # superposing the point load effects and adding results to point load M, delta
            for i, R in enumerate(self.beamReactions):
                a += R[0]
                b = L - a
                P_cuf = R[1]['Construction']
                P_c = config.construction_load_factor *P_cuf
                P_ll = R[1]['LIVE'] + self.reduceLiveLoads(config, R[1]['RLIVE'])
                P_u = max(1.2*R[1]['DEAD'] + 1.6*P_ll, 1.4*R[1]['DEAD'])
                
                P_dl = R[1]['DEAD']
                Vu += max(a, b)*P_u/L

                # actual max moment and deflection with one point load
                if numSpans == 2:
                    Mu_c += P_c * a*b/L
                    Mu += P_u * a*b/L
                    d_cuf += P_cuf * a*b*(a+2*b)*(3*a*(a+2*b))**0.5 / (27.0*E*Is*L)
                    d_ll_unnormalized += P_ll * a*b*(a+2*b)*(3*a*(a+2*b))**0.5 / (27.0*E*L)
                    d_dl_unnormalized += P_dl * a*b*(a+2*b)*(3*a*(a+2*b))**0.5 / (27.0*E*L)
                # superposed midspan moment and deflection with 4+ point loads
                else:
                    if a >= L/2.0:
                        Mu_c += P_c*b/2.0
                        Mu += P_u*b/2.0
                        d_cuf += P_cuf * b *0.5*L * (0.75*L**2 - b**2) / (6.0*E*Is*L)
                        d_ll_unnormalized += P_ll * b *0.5 * (0.75*L**2 - b**2) / (6.0*E)
                        d_dl_unnormalized += P_dl * b *0.5 * (0.75*L**2 - b**2) / (6.0*E)
                    else:
                        Mu_c += P_c*a/2.0
                        Mu += P_u*a/2.0
                        d_cuf += P_cuf * a *0.5*L * (0.75*L**2 - a**2) / (6.0*E*Is*L)
                        d_ll_unnormalized += P_ll * a *0.5 * (0.75*L**2 - a**2) / (6.0*E)
                        d_dl_unnormalized += P_dl * a *0.5 * (0.75*L**2 - a**2) / (6.0*E)

            #superposed midspan moment and deflection with concentrated point loads
            a = 0
            for pointLoad in self.pointLoads:
                a = pointLoad[0]
                b = L - a
                P_cuf = pointLoad[1]['Construction']
                P_c = P_cuf * config.construction_load_factor
                P_ll = pointLoad[1]['LIVE'] + self.reduceLiveLoads(config, pointLoad[1]['RLIVE'])
                P_dl = pointLoad[1]['DEAD']
                P_u = max(1.2*P_dl + 1.6*P_ll, 1.4*P_dl)
                
                
                Vu += max(a, b)*P_u/L
                if a >= L/2.0:
                    Mu_c += P_c*b/2.0
                    Mu += P_u*b/2.0
                    d_cuf += P_cuf * b *0.5*L * (0.75*L**2 - b**2) / (6.0*E*Is*L)
                    d_ll_unnormalized += P_ll * b *0.5 * (0.75*L**2 - b**2) / (6.0*E)
                    d_dl_unnormalized += P_dl * b *0.5 * (0.75*L**2 - b**2) / (6.0*E)
                else:
                    Mu_c += P_c*a/2.0
                    Mu += P_u*a/2.0
                    d_cuf += P_cuf * a *0.5*L * (0.75*L**2 - a**2) / (6.0*E*Is*L)
                    d_ll_unnormalized += P_ll * a *0.5 * (0.75*L**2 - a**2) / (6.0*E)
                    d_dl_unnormalized += P_dl * a *0.5 * (0.75*L**2 - a**2) / (6.0*E)

        return wd, wll, d_cuf, d_ll_unnormalized, d_dl_unnormalized, Mu_c, Mu, Vu


    def isCompositeFeasible(self, section, sec_info, action, camber, L, Beff, E, Fy, fpc, Yc, Ac, Wc, Rp, Asa, Fu, staticScheme, config):
        """Check if a composite beam design is feasible for strength, deflection, and vibration limits.

        Evaluates a candidate composite beam design per AISC 360 Chapter I for a
        given section, composite action level, and camber. Checks construction-stage
        strength and deflection (if unshored), ultimate shear, composite flexural
        strength via plastic stress distribution, service deflections (live load and
        total), and floor vibration acceleration per AISC Design Guide 11.

        Handles three composite action modes:
            - 'none': bare steel beam (no studs).
            - 'full': full composite action with minimum studs for full Tmax/Cmax.
            - 'partial': partial composite action, iterating over stud row counts.

        Args:
            section: Section designation string (e.g., 'W16X26').
            sec_info: Dictionary of section properties keyed by section name.
            action: Composite action level ('none', 'full', or 'partial').
            camber: Beam camber in inches.
            L: Beam span length in inches.
            Beff: Effective slab width in inches.
            E: Modulus of elasticity in psi.
            Fy: Yield stress in psi.
            fpc: Concrete compressive strength in psi.
            Yc: Total slab depth including deck in inches.
            Ac: Effective concrete area in square inches.
            Wc: Concrete unit weight in pcf.
            Rp: Stud position factor (0.75 parallel, 0.6 perpendicular to deck).
            Asa: Cross-sectional area of one shear stud in square inches.
            Fu: Ultimate tensile strength of shear stud in psi.
            staticScheme: String encoding the beam span configuration.
            config: Configuration object with design limits and parameters.

        Returns:
            Tuple of (feasible, solutions):
                feasible: True if at least one feasible solution exists.
                solutions: List of solution tuples (section, action, camber, L,
                    n_single_studs, n_double_studs, degree_of_composite_action),
                    or None if infeasible.
        """
        As = sec_info[section]['A']
        Av = sec_info[section]['Av']
        d = sec_info[section]['d']
        Is = sec_info[section]['Ix']
        bf = sec_info[section]['bf']
        tf = sec_info[section]['tf']
        tw = sec_info[section]['tw']
        Zx = sec_info[section]['Zx']
        W = sec_info[section]['W']/12.0 #convert to [in]

        phi = 0.9
        P0 = config.P0
        Beta = config.Beta
        a0_g = config.a0_g

        numSpans = int(staticScheme[0])
        wd, wll, d_cuf, d_ll_unnormalized, d_dl_unnormalized, Mu_c, Mu, Vu =  self.deriveBeamVerticalDeflectionsAndMoments(config, section, numSpans, E, L, Is)

        w_v = wd + wll + 0.01 # distributed line load
        W_vibration = w_v * L * 4
        if w_v == 0:
            W_vibration = float('inf') # Do not consider vibrations for elements with no assigned loads

        Mn_c = Zx * Fy * phi # resisting moment of steel section alone

        # Check ultimate and service conditions during construction
        if not config.construction_shoring:
            if Mu_c > Mn_c:
                self.compositeDesignFailures['Mc'] += 1
                return False, None
            if d_cuf - camber > L/config.max_C_deflection_ratio:
                self.compositeDesignFailures['Dc'] += 1
                return False, None

        # Check ultimate shear capacity
        Vn = phi * 0.6 *Av * Fy
        if Vn < Vu:
            self.compositeDesignFailures['Vu'] += 1
            return False, None

        Tmax = As * Fy
        Cmax = 0.85 * fpc * Ac
        stud_spacing = 12.0 #in
        N_rows = int(np.floor(L / (2.0 * stud_spacing))) # number of stud ROWS each half beam can fit (/2 for each half beam)
        Qn_single = min(0.5 * Asa * (fpc * (Wc)**1.5 * fpc**0.5)**0.5 * 1000.0, 1.0 * Rp * Asa * Fu) #lbs
        Qn_double = min(0.5 * Asa * (fpc * (Wc)**1.5 * fpc**0.5)**0.5 * 1000.0, 0.85 * Rp * Asa * Fu) #lbs

        if action == 'none':
            Mn = Mn_c
            if Mn < Mu:
                self.compositeDesignFailures['Mu'] += 1
                return False, None

            d_ll = d_ll_unnormalized / Is
            d_dl = d_dl_unnormalized / Is
            if d_ll > L/config.max_LL_deflection_ratio or d_ll + d_dl - camber > L/config.max_total_deflection_ratio:
                self.compositeDesignFailures['Du'] += 1
                return False, None

            fn = np.pi/2 * (E * Is * config.gravity / (w_v * L**4))**0.5
            acc = P0 * np.exp(-0.35*fn) / (Beta * W_vibration)
            if acc > a0_g and not self.isRoof:
                self.compositeDesignFailures['a0_g'] += 1
                return False, None

            return True, [(section, action, camber, L, 0, 0, 0)]

        if action == 'full':
            # case where no amount of studs can fit for full composite action (*2 to account for two studs per row)
            if min(Tmax, Cmax) > Qn_double * N_rows * 2:
                self.compositeDesignFailures['no_space'] += 1
                return False, None
            Qtotal_singles = N_rows * Qn_single

            # Case where double studs are needed for some or all of the stud rows
            if Qtotal_singles < min(Tmax, Cmax):
                # number of double-stud rows
                Nd = int(np.ceil((min(Tmax, Cmax) - N_rows * Qn_single) / (2.0 * Qn_double - Qn_single)))
                Ns = N_rows - Nd
                Qtotal = 2 * Nd * Qn_double + Ns * Qn_single
            # Case where single studs are enough to support Tmax
            else:
                Ns = int(np.ceil(min(Tmax, Cmax)/Qn_single))
                Nd = 0
                Qtotal = Ns * Qn_single

            a = min(Tmax, Cmax) / (0.85 * fpc * Beff)
            d1 = Yc - a / 2.0
            Mn = phi * As * Fy * (d / 2.0 + Yc - a / 2.0) #lb-in
            assert Mn >= Mn_c, 'Full composite moment lower than construction moment!!!!'
            if Mn < Mu:
                self.compositeDesignFailures['Mu'] += 1
                return False, None

            Yena = (As * d / 2.0 + (Qtotal / Fy) * (d + d1)) / (As + Qtotal / Fy)
            Ilb = Is + As * (Yena - d / 2.0)**2 + (Qtotal / Fy) * (d + d1 - Yena)**2
            It = 0.6 * Ilb + 0.4 * Is

            d_ll = d_ll_unnormalized / It
            d_dl = d_dl_unnormalized / It
            if d_ll > L/config.max_LL_deflection_ratio or d_ll + d_dl - camber > L/config.max_total_deflection_ratio:
                self.compositeDesignFailures['Du'] += 1
                return False, None

            fn = np.pi/2 * (E * Ilb * config.gravity / (w_v * L**4))**0.5
            acc = P0 * np.exp(-0.35*fn) / (Beta * W_vibration)
            if acc > a0_g and not self.isRoof:
                self.compositeDesignFailures['a0_g'] += 1
                return False, None


            return True, [(section, action, camber, L, Ns*2, Nd*4, 1.0)]

        else:
            feasible_solutions = []
            for i in range(1, N_rows + 1):
                Qtotal = i * Qn_single

                if Qtotal >= min(Tmax, Cmax):
                    continue
                a = Qtotal / (0.85 * fpc * Beff)
                d1 = Yc - a / 2.0 # distance from top of the flange to the centroid of compression in the slab
                Cs = (Tmax - Qtotal) / 2.0 # compression in the steel section
                d4 = (Cs - bf * tf * Fy) / (tw * Fy) #depth of web in compression
                d2 = (bf * tf * Fy * tf / 2.0 + tw * d4 * Fy * (tf + d4 / 2.0)) / Cs
                deg = np.round(100* Qtotal / min(Tmax, Cmax), 0) # degree of composite action

                Mn = phi * Qtotal * (d1 + d2) + phi * As * Fy * (d / 2.0 - d2)
                if Mn < Mn_c or d4 < 0:
                    continue

                if Mn < Mu:
                    self.compositeDesignFailures['Mu'] += 1
                    continue

                Yena = (As * d / 2.0 + (Qtotal / Fy) * (d + d1)) / (As + Qtotal / Fy)
                Ilb = Is + As * (Yena - d / 2.0)**2 + (Qtotal / Fy) * (d + d1 - Yena)**2
                It = 0.6 * Ilb + 0.4 * Is

                d_ll = d_ll_unnormalized / It
                d_dl = d_dl_unnormalized / It
                if d_ll > L/config.max_LL_deflection_ratio or d_ll + d_dl - camber > L/config.max_total_deflection_ratio:
                    self.compositeDesignFailures['Du'] += 1
                    continue

                fn = np.pi/2 * (E * Ilb * config.gravity / (w_v * L**4))**0.5
                acc = P0 * np.exp(-0.35*fn) / (Beta * W_vibration)
                if acc > a0_g and not self.isRoof:
                    self.compositeDesignFailures['a0_g'] += 1
                    continue

                feasible_solutions.append((section, action, camber, L, i * 2, 0, deg))

            if len(feasible_solutions) == 0:
                return False, None
            else:
                return True, feasible_solutions


    def optimalCompositeSizing(self, sec_info, config, coster, compositeMap, offspring_d = None):
        """Find the lowest-cost feasible composite beam design across all sections, cambers, and actions.

        Iterates over all available W-sections, camber options, and composite action
        levels to find the cheapest design that satisfies strength, deflection, and
        vibration criteria. Results are cached in compositeMap to avoid recomputation
        for beams with identical loading and geometry. Stores the optimal design in
        self.compositeDesign and updates self.size.

        If offspring_d is provided and composite_constructability is enabled, enforces
        a minimum beam depth to ensure the supporting beam is at least as deep as
        the beams it supports.

        Args:
            sec_info: Dictionary of W-section properties keyed by section name.
            config: Configuration object with design parameters and camber options.
            coster: Cost estimator object with computeCompositeMemberCost method.
            compositeMap: Cache dictionary mapping load/geometry tuples to optimal designs.
            offspring_d: List of depths of supported beams framing into this one, or None.
        """
        assert self.group == 'COMPOSITE_GRAVITY', 'ERROR: Noncomposite Member ({}) in Composite Design'.format(self.ID)
        L = self.L #in
        Beff = self.Beff #in
        Fy = self.Fy #psi
        E = self.E #psi
        Yc = config.Yc #in
        hr = config.hr #in height of steel deck
        Wc = config.Wc #psf
        Fu = config.Fu #psi
        Asa = config.Asa #in2
        fpc = config.fpc # psi

        wcuf = self.gravityLoads['construction'] #lb/in unfactored loads during construction
        wll = self.gravityLoads['live'] + abs(self.reduceLiveLoads(config, self.gravityLoads['rlive'])) #lb/in unfactored live loads after construction
        wd = self.gravityLoads['dead']

        if offspring_d not in (None, []) and config.composite_constructability:
            min_d = max(offspring_d)
        else:
            min_d = 0.0

        if self.parallel:
            Ac = Yc * Beff #in2
            Rp = 0.75
        else:
            Ac = (Yc - hr) * Beff #in2 - subtract wr from Yc when the deck is perpendicular to the beam
            Rp = 0.6

        # Make sure action options are updated in parametric studies
        if self.actions != ['none']: # nothing to do if it's already non composite action only
            self.actions = config.actions # make sure its composite options match with current parametric run

        self.compositeDesignFailures = collections.defaultdict(int)
        best_cost = float('inf')
        cheapest_design = None



        for section in sec_info:
            if sec_info[section]['d'] < min_d or sec_info[section]['d'] > config.max_composite_depth:
                continue
            for camber in config.compositeCambers:
                for action in self.actions:   
                    feasible, solutions = self.isCompositeFeasible(section, sec_info, action, camber, L, Beff, E, Fy, fpc, Yc, Ac, Wc, Rp, Asa, Fu, self.staticScheme, config)
                    if feasible:
                        for solution in solutions:
                            result, breakdown = coster.computeCompositeMemberCost(self, solution, offspring_d)
                            new_cost = result['total']

                            if new_cost < best_cost:
                                best_cost = new_cost

                                self.compositeDesign = (solution, result, breakdown)




        assert self.compositeDesign is not None, '\t COMPOSITE UNSIZABLE: {}'.format(self.ID)
        self.size = self.compositeDesign[0][0]
        compositeMap[(wcuf, wll, wd, Beff, Yc, hr, L, E, len(self.beamReactions), len(self.pointLoads), self.parallel, tuple(self.actions), self.trib_width, self.staticScheme, min_d)] = (self.compositeDesign, self.compositeDesignFailures)


    def optimalNonCompositeSizing(self, sec_info, config, coster):
        """Find the lowest-cost feasible non-composite beam design across all available sections.

        Iterates over all sections of the member's section_type, checks AISC strength
        feasibility, computes cost for each feasible section, and selects the cheapest.
        Stores the result in self.design and updates self.size.

        Args:
            sec_info: Dictionary of section databases keyed by section type.
            config: Configuration object with design parameters.
            coster: Cost estimator object with computeNonCompositeMemberCost method.
        """
        assert self.group == 'NONCOMPOSITE_GRAVITY', 'ERROR: Composite or Frame Member in Noncomposite Design'
        sections = sec_info[self.section_type]
        best_cost = float('inf')
        cheapest_design = None
        LTB = config.LTB
        self.design = None

        for section in sections:
            feasible, P_ratio, M3_ratio, M2_ratio, V2_ratio, T_ratio = self.check_feasibility(config, sections, section, LTB)
            if feasible:
                result, breakdown = coster.computeNonCompositeMemberCost(self, section)
                new_cost = result['total']
                if new_cost < best_cost:
                    best_cost = new_cost
                    self.design = (section, result, breakdown)
        assert self.design is not None, '\t NONCOMPOSITE UNSIZABLE: {}'.format(self.ID)
        self.size = self.design[0]


    def strengthSizing(self, structure, config, sec_info, coster):
        """Size frame members by selecting the cheapest section that satisfies strength requirements.

        Iterates over all available sections, checks AISC strength feasibility, and
        records all feasible sections. For frame beams (ID contains 'BE'), computes
        composite or non-composite cost depending on configuration. For columns and
        braces, computes non-composite cost. Selects the cheapest feasible design
        and appends results to the structure's strength design tracking lists.

        Args:
            structure: Parent Structure object for tracking feasible sections.
            config: Configuration object with design parameters.
            sec_info: Dictionary of section databases keyed by section type.
            coster: Cost estimator object.

        Returns:
            The cheapest feasible section designation string.
        """
        assert self.group == 'FRAMES', 'ERROR: Composite or Noncomposite Member in Frame Design'
        self.feasible_sections = []
        sections = sec_info[self.section_type]
        best_cost = float('inf')
        cheapest_design = None
        LTB = structure.config.LTB
        self.design = None

        for section in sections:
            feasible, P_ratio, M3_ratio, M2_ratio, V2_ratio, T_ratio = self.check_feasibility(config, sections, section, LTB)
            if feasible:
                self.feasible_sections.append(section)
                if 'BE' in self.ID:
                    # [section, action, camber, L, n_single_studs, n_double_studs, deg]
                    if config.composite_frames:
                        ns = int(int(config.frame_stud_rows) == 1) * self.L/12
                        nd = int(int(config.frame_stud_rows) == 2) * self.L/12*2
                        result, breakdown = coster.computeCompositeMemberCost(self, [section, 'full', 0, self.L, ns, nd, 100])
                    else:
                        result, breakdown = coster.computeCompositeMemberCost(self, [section, 'none', 0, self.L, 0, 0, 0])
                else:
                    result, breakdown = coster.computeNonCompositeMemberCost(self, section)
                new_cost = result['total']
                if new_cost < best_cost:
                    best_cost = new_cost
                    self.design = (section, result, breakdown)

        assert self.design is not None, '\tSTRENGTH UNSIZABLE: {}'.format(self.ID)
        structure.strength_feasible_sections.append(self.feasible_sections)
        cheapest_sec = self.design[0]
        structure.strengthDesign.append(cheapest_sec)
        return cheapest_sec


    def updateFrameMemberCost(self, utility, config, coster):
        """Recompute the cost breakdown for a frame member based on its current assigned size.

        Called after drift-based resizing changes a frame member's section. Recalculates
        composite cost for beams or non-composite cost for columns/braces and updates
        self.design with the new cost breakdown.

        Args:
            utility: Utility object (unused but part of interface).
            config: Configuration object with composite frame settings.
            coster: Cost estimator object.
        """
        section = self.size
        if 'BE' in self.ID:
            # [section, action, camber, L, n_single_studs, n_double_studs, deg]
            if config.composite_frames:
                ns = int(int(config.frame_stud_rows) == 1) * self.L/12
                nd = int(int(config.frame_stud_rows) == 2) * self.L/12*2
                result, breakdown = coster.computeCompositeMemberCost(self, [section, 'full', 0, self.L, ns, nd, 100])
            else:
                result, breakdown = coster.computeCompositeMemberCost(self, [section, 'none', 0, self.L, 0, 0, 100])
        else:
            result, breakdown = coster.computeNonCompositeMemberCost(self, section)

        self.design = (section, result, breakdown)


    def check_feasibility(self, config, sec_info, sec, LTB):
        """Check AISC 360 strength feasibility for a candidate section.

        Computes axial (Chapter E/D), flexural (Chapter F), shear (Chapter G),
        and torsional capacities for all supported section types (W, C, L, ROUND,
        SQUARE). Applies AISC interaction equations (H1-1a/b) for combined axial
        and bending, with special provisions for HSS torsion interaction and
        ANSI/AISC 341-16 seismic compactness limits for SMF members.

        Section-specific capacity calculations include:
            - W shapes: Chapters E3, F2/F3, G2, with slender element reductions.
            - C channels: Chapters E3/E4 (flexural-torsional buckling), F2, F6, G2.
            - L angles: Chapter E5 (single angle), F10, G4.
            - ROUND HSS: Chapter E3 with local buckling Q factor, F8, G6.
            - SQUARE HSS: Chapter E3/E7, F7, G2.

        Args:
            config: Configuration object with SMF flag, min_col_depth, etc.
            sec_info: Section property database (dict for W/ROUND/SQUARE,
                DataFrame for C/L).
            sec: Section designation string to evaluate.
            LTB: Whether to consider lateral-torsional buckling.

        Returns:
            Tuple of (feasible, P_ratio, M3_ratio, M2_ratio, V2_ratio, T_ratio):
                feasible: True if the section satisfies all strength checks.
                P_ratio: Axial demand-to-capacity ratio.
                M3_ratio: Strong-axis moment demand-to-capacity ratio.
                M2_ratio: Weak-axis moment demand-to-capacity ratio.
                V2_ratio: Shear demand-to-capacity ratio.
                T_ratio: Torsion demand-to-capacity ratio.
        """
        pr = float(self.maxP)
        mry = abs(float(self.maxM2))
        mrx = max(abs(float(self.maxM3)), abs(float(self.minM3)))
        vr = abs(float(self.maxV2))
        tr = abs(float(self.maxT))
        E = self.E
        if self.group == 'FRAMES':
            E *= self.tau
        Fy = self.Fy
        G = self.G
        K = self.K
        l = self.Ly
        Lx = self.Lx
        Ly = self.Ly
        Ry = 1.1 #ASTM A992/A992M (Table A3.1)
        Cb = self.Cb

        if self.section_type == 'L':
            A = sec_info.loc[sec, 'A']
            d = sec_info.loc[sec, 'd']
            t = sec_info.loc[sec, 't']
            rx = sec_info.loc[sec, 'rx']
            ry = sec_info.loc[sec, 'ry']
            rz = sec_info.loc[sec, 'rz']
            b_t = sec_info.loc[sec, 'b_t']
            b = sec_info.loc[sec, 'b']
            W = sec_info.loc[sec, 'W']
            Iz = sec_info.loc[sec, 'Iz']
            Sx = sec_info.loc[sec, 'Sx']
            Sy = sec_info.loc[sec, 'Sy']
            J = sec_info.loc[sec, 'J']
            beta_w = 0.0

            if K*max(Lx/rx, Ly/ry, Lx/rz, Ly/rz) > 200 and 'CO' in self.ID:
                return False,-1,-1,-1,-1,-1

            if b_t <= 0.45*np.sqrt(E/Fy):
                C_s = 'NS'
            else:
                C_s = 'S'

            if b_t <= 0.54*np.sqrt(E/Fy):
                FL_s = 'C'
            elif b_t > 0.54*np.sqrt(E/Fy) and b_t <= 0.91*np.sqrt(E/Fy):
                FL_s = 'NC'
            else:
                FL_s = 'S'
    
            Q = 1.0 #Without Slender Elements

            if C_s == "S":   #E7 With Slender Elements 
                if b_t <= 0.45*np.sqrt(E/Fy): #E7-10, single angle
                    Q = 1.0
                elif b_t > 0.45*np.sqrt(E/Fy) and b_t < 0.91*np.sqrt(E/Fy):
                    Q = 1.34 - 0.76*b_t*np.sqrt(Fy/E)
                else:
                    Q = 0.53*E/(Fy*b_t**2)
        
            # Section E5, space truss
            L_r = max(Lx/rx,Ly/ry)
            if L_r <= 75:
                K_L_r = 60+0.8*L_r  #E5-3
            else:
                K_L_r = min(45+L_r, 200)

            fe =np.pi**2*E/(K_L_r)**2   #E3-4

            if (Q*Fy/fe) <= 2.25:
                fcr = Q*Fy*0.658**(Q*Fy/fe)  #E7-2
            else:
                fcr = 0.877*fe

            # Mcx & Mcy

            My = max(Sx,Sy)*Fy      #Yield moment

            # Yielding
            mc1 = 0.9*1.5*My        #F10-1

            # Lateral-Torsional Buckling
            """
            # Equal-leg angles
            Me = 0.46*E*b**2*t**2*Cb/Lb     #F10-4
            """

            # Unequal-leg/ Equal-leg
            Me = 4.9*E*Iz*Cb/Lx**2*(np.sqrt(beta_w**2+0.052*(Lx*t/rz)**2)+beta_w)  #F10-5

            if Me <= My:            #F10-2~3
                mc2 = 0.9*(0.92-0.17*Me/My)*Me
            else:
                mc2 = 0.9*min((1.92-1.17*np.sqrt(My/Me))*My, 1.5*My)

            # Leg Local Buckling  E10-7~9
            if FL_s == "C": 
                mc3  = min(mc1,mc2)
            elif FL_s == "NC":  
                mc3 = 0.9*Fy*0.80*(2.43-1.72*(b_t)*np.sqrt(Fy/E))     
            elif FL_s == "S":  
                Fcr = 0.71*E/(b_t**2)
                mc3 = 0.9*Fcr*0.80
            mcx = mcy = min(mc1, mc2, mc3)

            # V AISC G4

            Aw = b*t #b is the width of the leg resisting the shear force, in. (mm)
                     #t is the thickness of angle leg
            kv = 1.2
            h_tw = b_t

            if h_tw <= 1.10*np.sqrt(kv*E/Fy): # AISC G2-3~5
                Cv = 1.0
            elif 1.10*np.sqrt(kv*E/Fy) < h_tw <= 1.37*np.sqrt(kv*E/Fy):
                Cv = 1.10*np.sqrt(kv*E/Fy)/(h_tw)
            else:
                Cv = 1.51*kv*E/((h_tw)**2*Fy)

            vc = 0.9*0.6*Fy*Aw*Cv #G2-1

            # T
            tc = 0.9 * min(0.6*Fy, fcr)*G*J

        if self.section_type == 'C':

            A=sec_info.loc[sec,'A']
            d=sec_info.loc[sec,'d']
            tf=sec_info.loc[sec,'tf']
            tw=sec_info.loc[sec,'tw']
            rx= sec_info.loc[sec,'rx']
            ry= sec_info.loc[sec,'ry']
            b_t=sec_info.loc[sec,'b_t']
            bf = sec_info.loc[sec,'bf']
            h_tw=sec_info.loc[sec,'h_tw']
            W=sec_info.loc[sec,'W']
            J=sec_info.loc[sec,'J']
            Ix=sec_info.loc[sec,'Ix']
            Iy=sec_info.loc[sec,'Iy']
            Zx=sec_info.loc[sec,'Zx']
            Zy=sec_info.loc[sec,'Zy']
            Sx =sec_info.loc[sec,'Sx']
            Sy = sec_info.loc[sec,'Sy']
            Cw = sec_info.loc[sec,'Cw']
            H = sec_info.loc[sec,'H']
            ro = sec_info.loc[sec,'ro']
            rts = sec_info.loc[sec,'rts']

            if K * max(Lx/rx, Ly/ry) > 200.0 and 'CO' in self.ID:
                return False, -1, -1, -1, -1, -1

            C_s = 'S'
            if b_t <= 0.56*np.sqrt(E/Fy):
                C_s = 'NS'

            FF_s = 'S'
            if b_t <= 0.38*np.sqrt(E/Fy):
                FF_s = 'C'
            elif b_t > 0.38*np.sqrt(E/Fy) and b_t <= 1.0*np.sqrt(E/Fy):
                FF_s = 'NC'

            FW_s = 'S'
            if h_tw <= 3.76*np.sqrt(E/Fy):
                FW_s = 'C'
            elif h_tw > 3.76*np.sqrt(E/Fy) and h_tw <= 5.70*np.sqrt(E/Fy):
                FW_s = 'NC'

            #Pc
            Q = 1.0 #Without Slender Elements
            if C_s == "S":  ##E7 With Slender Elements 
                if b_t <= 0.56*np.sqrt(E/Fy):
                    Q = 1.0
                elif b_t > 0.56*np.sqrt(E/Fy) and b_t < 1.03*np.sqrt(E/Fy):
                    Q = 1.415 - 0.74*b_t*np.sqrt(Fy/E)
                else:
                    Q = 0.69*E/(Fy*b_t**2)
        
            #FLEXURAL BUCKLING
            fe_f = min(np.pi**2*E/(K*Ly/ry)**2, np.pi**2*E/(K*Lx/rx)**2)   #E3-4

            #TORSIONAL AND FLEXURAL-TORSIONAL BUCKLING
            fey = np.pi**2*E/(K*Ly/ry)**2
            fez = (np.pi**2*E*Cw/(K*l)**2 + G*J)/(A+ro**2)

            fe_tf = (fey+fez)/(2*H)*(1-np.sqrt(1-4*fey*fez*H/(fey+fez)**2))

            fe = min(fe_f,fe_tf)

            if (Q*Fy/fe) <= 2.25:
                fcr = Q*Fy*0.658**(Q*Fy/fe)  #E7-2
            else:
                fcr = 0.877*fe

            # Mcx & Mcy:
            Lp = 1.76*ry*np.sqrt(E/Fy)
            h0 = d-tf
            c = h0/2*np.sqrt(Ix/Cw)  #F2-8b
            Lr = 1.95*rts*E/(0.7*Fy)*np.sqrt( J*c/(Sx*h0) + np.sqrt( (J*c/(Sx*h0))**2 + 6.76*(0.7*Fy/E)**2) )
            lamda = bf/(2*tf)
            lamda_pf = 0.38*np.sqrt(E/Fy)
            lamda_rf = np.sqrt(E/Fy)

            # Mcx - strong axis, AISC Section F2

            if (Lx <= Lp):
                mcx = 0.9*Fy*Zx
            elif (Lx > Lp and Lx <= Lr):
                mp = Fy*Zx
                mcx = 0.9* min(mp, Cb*(mp - (mp-0.7*Fy*Sx)*(l-Lp)/(Lr-Lp)))
            else:
                mp = Fy*Zx
                mcx = 0.9* min(mp, Sx* Cb*np.pi**2*E/((l/rts)**2) * np.sqrt(1+ 0.078*J/(Sx*h0)*(l/rts)**2))

            # Mcy - weak axis  AISC Section F6

            if FF_s == "C":
                mcy = 0.9* min(Fy*Zy, 1.6*Fy*Sy)
            elif FF_s == "NC":
                mp = min(Fy*Zy, 1.6*Fy*Sy)
                mcy = 0.9 * (mp - (mp - 0.7*Fy*Sy)*(lamda-lamda_pf)/(lamda_rf-lamda_pf))
            elif FF_s == "S":
                mcy = 0.9* 0.69*E/(b_t**2)*Sy


            # V  AISC G2

            kv = 5  # if h/tw < 260 and webs without transverse stiffeners

            if h_tw <= 1.10*np.sqrt(kv*E/Fy): # AISC G2-3~5
                Cv = 1.0
            elif 1.10*np.sqrt(kv*E/Fy) < h_tw <= 1.37*np.sqrt(kv*E/Fy):
                Cv = 1.10*np.sqrt(kv*E/Fy)/(h_tw)
            else:
                Cv = 1.51*kv*E/((h_tw)**2*Fy)
            Aw = d*tw #area of web, the overall depth times the web thickness, dtw, in^2

            vc = 0.9*0.6*Fy*Aw*Cv #G2-1

            # T
            tc = 0.9 * min(0.6*Fy, fcr) *G*J

        if self.section_type == 'SQUARE':

            A=sec_info[sec]['A']
            Ix=sec_info[sec]['Ix']
            Iy=sec_info[sec]['Iy']
            Z=sec_info[sec]['Z']
            S=sec_info[sec]['S']
            B=sec_info[sec]['B']
            b_t=sec_info[sec]['b_t']
            r = sec_info[sec]['r']
            t = sec_info[sec]['t']
            h_t = sec_info[sec]['h_t']
            b = sec_info[sec]['b']
            rx = ry = r
            t = B/b_t
            h = h_t * t

            if K * max(Lx/rx, Ly/ry) > 200.0 and 'CO' in self.ID:
                return False, -1, -1, -1, -1, -1

            C_s = 'NS'
            if b_t >= 0.56*np.sqrt(E/Fy):
                C_s = 'S'

            FF_s = 'NC'
            if b_t <= 1.12*np.sqrt(E/Fy):
                FF_s = 'C'
            elif b_t > 1.40*np.sqrt(E/Fy):
                FF_s = 'S'

            FW_s = 'NC'
            if h_t <= 2.42*np.sqrt(E/Fy):
                FW_s = 'C'
            elif h_t > 5.70*np.sqrt(E/Fy):
                FW_s = 'S'

            # Pc
            Q = 1.0
            if C_s == "S":
                be=min(b,1.92*t*np.sqrt(E/Fy)*(1 - 0.38/b_t * np.sqrt(E/Fy)))
                Be=be+2*t
                Ae=Be*t*2 + (Be-(2*t))*t*2
                Q= min(1,Ae/A)
            

            fe= min(np.pi**2*E/(K*Ly/ry)**2, np.pi**2*E/(K*Lx/rx)**2)
            if (Q*Fy/fe)<=2.25:
                fcr=Q*Fy*0.658**(Q*Fy/fe)
            else:
                fcr=0.877*fe

            # Mcx & Mcy
            if FF_s == "C":     # Compact Flange
                mcx = mcy = 0.9*Z*Fy
            elif FF_s == "NC":  # Non-Compact Flange
                mp = Z*Fy
                mcx = mcy = 0.9* min(mp, mp-(mp-Fy*S)*(3.57*b_t*np.sqrt(Fy/E)-4.0))
            elif FF_s == "S":   # Slender Flange
                be = min(b,1.92*t*np.sqrt(E/Fy)*(1 - 0.38/b_t * np.sqrt(E/Fy)))
                Be=be+2*t
                Se = ((Be**4)/12.0 - (be**4)/12.0)*2/Be
                mcx = mcy = 0.9 *Fy*Se
            if FW_s == "NC":    # Check Web after flange
                mp = Z*Fy
                mcx = mcy = 0.9 * min(mcx,mp-(mp-Fy*S)*(0.305*h_t*np.sqrt(Fy/E)-0.738))

            # V
            Aw = 2*h*t
            kv = 5
            Cv = 1
            if h_t > 1.1*np.sqrt(kv*E/Fy) and h_t <= 1.37*np.sqrt(kv*E/Fy):
                Cv = 1.10*np.sqrt(kv*E/Fy)/h_t
            elif h_t > 1.37*np.sqrt(kv*E/Fy):
                Cv = 1.51*kv*E/(h_t**2 * Fy)
            vc = 0.6*Fy*Aw*Cv

            #T
            fcr_t = 0.6*Fy
            if h_t > 2.45*np.sqrt(E/Fy) and h_t <= 3.07*np.sqrt(E/Fy):
                fcr_t = 0.6*Fy * (2.45*np.sqrt(E/Fy)) / h_t
            elif h_t > 3.07*np.sqrt(E/Fy) and h_t <= 260:
                fcr_t = 0.458*np.pi**2*E/(h_t**2)

            C = 2*(B-t)*(h-t)*t - 4.5*(4-np.pi)*t**3
            tc = 0.9 * C * fcr_t


        if self.section_type == 'ROUND':

            A=sec_info[sec]['A']
            Ix=sec_info[sec]['Ix']
            Iy=sec_info[sec]['Iy']
            Z=sec_info[sec]['Z']
            S=sec_info[sec]['S']
            D=sec_info[sec]['D']
            d_t=sec_info[sec]['d_t']
            r = sec_info[sec]['r']
            rx = ry = r
            t = D/d_t

            if K * max(Lx/rx, Ly/ry) > 200.0 and 'CO' in self.ID:
                return False, -1, -1, -1, -1, -1

            C_s = 'NS'
            if d_t >= 0.11*E/Fy:
                C_s = 'S'

            F_s = 'NC'
            if d_t <= 0.07*E/Fy:
                F_s = 'C'
            elif d_t > 0.31*E/Fy:
                F_s = 'S'
        
            # Pc
            Q = 1.0
            if C_s == "S":
                Q = 0.038*E/(Fy*d_t) + 2/3
            
            fe= min(np.pi**2*E/(K*Ly/ry)**2, np.pi**2*E/(K*Lx/rx)**2)
            if (Q*Fy/fe)<=2.25:
                fcr=Q*Fy*0.658**(Q*Fy/fe)
            else:
                fcr=0.877*fe        
            # Mcx & Mcy
            if F_s == "C":
                mcx = mcy = 0.9*Z*Fy
            elif F_s == "NC":
                mcx = mcy = 0.9* min(Z*Fy, (0.021*E/d_t + Fy)*S)      
            elif F_s == "S":
                mcx = mcy = 0.9* min (Z*Fy, (0.021*E/d_t + Fy)*S, 0.33*E*S/d_t)
                
            # V        
            vc = 0.9 * 0.78*E/(d_t**(3/2)) * A/2

            # T
            fcr_t = min(0.6*Fy, max ( 1.23*E/(np.sqrt(Lx/D) *(d_t)**(5/4)), 0.6*E/(d_t**1.5)))
            C = np.pi*(D-t)**2 * t/2
            tc = 0.9 * C * fcr_t


        if self.section_type == 'W':
            A = sec_info[sec]['A']
            Iy = sec_info[sec]['Iy']
            Zx = sec_info[sec]['Zx']
            Zy = sec_info[sec]['Zy']
            Sx = sec_info[sec]['Sx']
            Sy = sec_info[sec]['Sy']
            d = sec_info[sec]['d']
            b_t = sec_info[sec]['b_t'] #bf/2tf (half the flange width over the flange thickness)
            tf = sec_info[sec]['tf']
            tw = sec_info[sec]['tw']
            bf = sec_info[sec]['bf']
            h_tw = sec_info[sec]['h_tw']
            J = sec_info[sec]['J']
            rts = sec_info[sec]['rts']
            rx = sec_info[sec]['rx']
            ry = sec_info[sec]['ry']
            Ix = self.composite_frame_Ix[sec][0]

            if d < config.min_col_depth:
                return False, -1, -1, -1, -1, -1

            if K * max(Lx/rx, Ly/ry) > 300.0:
                return False, -1, -1, -1, -1, -1

            # ANSI/AISC 341-16 D1.2b (SMF must comply with high-ductility requirements)
            if config.SMF and self.group == 'FRAMES' and (b_t > 0.32 * (E/(Ry*Fy))**0.5 or h_tw > 1.57 * (E/(Ry*Fy))**0.5):
                return False, -1, -1, -1, -1, -1


            #CF_s, CW_s, FF_s, FW_s
            CF_s = 'NS'
            if b_t >= 0.56*np.sqrt(E/Fy):
                CF_s = 'S'

            CW_s = 'NS'
            if h_tw >= 1.49*np.sqrt(E/Fy):
                CW_s = 'S'

            FF_s = 'NC'
            if b_t <= 0.38*np.sqrt(E/Fy):
                FF_s = 'C'
            elif b_t > np.sqrt(E/Fy):
                FF_s = 'S'

            FW_s = 'NC'
            if h_tw <= 3.76*np.sqrt(E/Fy):
                FW_s = 'C'
            elif h_tw > 5.70*np.sqrt(E/Fy):
                FW_s = 'S'
        
            #Pc
            Q = 1.0
            if CF_s == "S":
                if b_t <= 0.56*np.sqrt(E/Fy):
                    Q = 1.0
                elif b_t > 0.56*np.sqrt(E/Fy) and b_t < 1.03*np.sqrt(E/Fy):
                    Q = 1.415 - 0.74*b_t*np.sqrt(Fy/E)
                else:
                    Q = 0.69*E/(Fy*b_t**2)

            fe = min(np.pi**2*E/(K*Ly/ry)**2, np.pi**2*E/(K*Lx/rx)**2)
            if (Q*Fy/fe)<=2.25:
                fcr=Q*Fy*0.658**(Q*Fy/fe)
            else:
                fcr=0.877*fe
        
            # Mcx - strong axis
            Lp = 1.76*ry*np.sqrt(E/Fy)
            h0 = d - tf
            Lr = 1.95*rts*E/(0.7*Fy)*np.sqrt( J/(Sx*h0) + np.sqrt( (J/(Sx*h0))**2 + 6.76*(0.7*Fy/E)**2) )
            Sxc = Sxt = 4*bf*(tf**3)/(3*d) + 2*bf*tf*d - 2*bf*(tf**2)
            lamda = bf/(2*tf)
            lamda_pf = 0.38*np.sqrt(E/Fy)
            lamda_rf = np.sqrt(E/Fy)

            # AISC Section F2 - compact flanges and web
            if FF_s == "C" and FW_s == "C":       
                if (l <= Lp or not LTB):
                    mcx = 0.9*Fy*Zx
                elif (l > Lp and l <= Lr):
                    mp = Fy*Zx
                    mcx = 0.9* min(mp, Cb*(mp - (mp - 0.7*Fy*Sx)*(l - Lp)/(Lr - Lp)))
                else:
                    mp = Fy*Zx
                    mcx = 0.9* min(mp, Sx* Cb*np.pi**2*E/((l/rts)**2) * np.sqrt(1+ 0.078*J/(Sx*h0)*(l/rts)**2))
            
            # AISC Section F3 - non-compact or slender flanges, and compact web
            elif (FF_s == "NC" or FF_s == "S") and FW_s == "C":
                # LTB = local torsional buckling, CFLB = compression flange local buckling
                if (l <= Lp or not LTB):
                    mcx_ltb = 0.9*Fy*Zx
                elif (l > Lp and l <= Lr):
                    mp = Fy*Zx
                    mcx_ltb = 0.9* min(mp, Cb*(mp - (mp-0.7*Fy*Sx)*(l-Lp)/(Lr-Lp)))
                else:
                    mp = Fy*Zx
                    mcx_ltb = 0.9* min(mp, Sx* Cb*np.pi**2*E/((l/rts)**2) * np.sqrt(1+ 0.078*J/(Sx*h0)*(l/rts)**2))

                if (FF_s == "NC"):
                    mp = Fy*Zx
                    mcx_cflb = 0.9* (mp-(mp-0.7*Fy*Sx)*(lamda-lamda_pf)/(lamda_rf-lamda_pf))       
                elif (FF_s == "S"):
                    kc = min(max(4/np.sqrt(h_tw), 0.35),0.76)
                    mcx_cflb = 0.9* 0.9*E*kc*Sx/(lamda**2)
                mcx = min(mcx_ltb, mcx_cflb)
            
            # AISC Section F4 - non-compact web
            # AISC Section F4 - non-compact web (not encountered in this design)
            elif FW_s == "NC":
                return False,-1,-1,-1,-1,-1

            # AISC Section F5 - slender web (not encountered in this design)
            elif FW_s == "S":
                return False,-1,-1,-1,-1,-1
                
            # Mcy - weak axis
            if FW_s == "C":
                mcy = 0.9* min(Fy*Zy, 1.6*Fy*Sy)
            elif FW_s == "NC":
                mp = min(Fy*Zy, 1.6*Fy*Sy)
                mcy = 0.9 * (mp - (mp - 0.7*Fy*Sy)*(lamda - lamda_pf)/(lamda_rf - lamda_pf))
            elif FW_s == "S":
                mcy = 0.9* 0.69*E/(b_t**2)*Sy
                        
            # V
            Cv = 1.0
            kv = 5.34
            if h_tw > 2.24*np.sqrt(E/Fy) and h_tw > 1.1*np.sqrt(kv*E/Fy):
                Cv = 1.1*np.sqrt(kv*E/Fy)/h_tw
                
            vc = 0.9* 0.6*Fy*(d-2*tf)*tw*Cv

            # T
            tc = 0.9 * min(0.6*Fy, fcr)*G*J

        if pr < 0:
            pc= -(fcr*A)*0.9 # Compression strength (minus sign eliminates sign of pr)
        else:
            pc = (A*Fy)*0.75 # Tension strength

        self.Pc = abs(pc/0.9) # needed for panel zone strength of RBS connection

        # Compliance equations for all section types:

        # strength check


        P_ratio = pr/pc
        M3_ratio = mrx/mcx
        M2_ratio = mry/mcy
        V2_ratio = vr/vc
        T_ratio = tr/tc



        assert (P_ratio >= 0 and M3_ratio >= 0 and M2_ratio >= 0 and T_ratio >= 0), 'ERROR: negative strength ratio'

        assert T_ratio < 0.1, 'ERROR: torsion d/c ratio too high, something is wrong.' 

        if (pr/pc) >= 0.2:
            util = pr/pc + 8.0/9.0*(abs(mrx/mcx) + abs(mry/mcy))
        else:
            util = pr/(2.0*pc) + (abs(mrx/mcx) + abs(mry/mcy))

        if self.section_type == 'W':
            # ANSI/AISC SMF provisions Table D1.1
            Ca = pr/(0.9* Fy*A*Ry)

            if config.SMF and self.group == 'FRAMES' and ((Ca <= 0.114 and h_tw > 2.57*(E/(self.tau*Ry*Fy))**0.5)):
                return False, P_ratio, M3_ratio, M2_ratio, V2_ratio, T_ratio
            if util <= 1.0 and vr/vc <= 1.0:
                return True, P_ratio, M3_ratio, M2_ratio, V2_ratio, T_ratio

            return False, P_ratio, M3_ratio, M2_ratio, V2_ratio, T_ratio

        elif self.section_type == 'ROUND' or self.section_type == 'SQUARE':

            if tr/tc <= 0.20 and util <= 1.0:
                return True, P_ratio, M3_ratio, M2_ratio, V2_ratio, T_ratio
            elif tr/tc > 0.20 and ((pr/pc + mrx/mcx + mry/mcy) + (vr/vc + tr/tc)**2) <= 1.0:
                return True, P_ratio, M3_ratio, M2_ratio, V2_ratio, T_ratio
            return False, P_ratio, M3_ratio, M2_ratio, V2_ratio, T_ratio

        else:
            raise NotImplementedError('NEED TO REVIEW LRFD LOGIC FOR C AND L SECTIONS')


    def computeWeightCost(self, structure):
        """Calculate the material weight cost for this member based on section weight and length.

        Computes self.weightCost using the section's linear weight (plf or kg/m)
        multiplied by member length and a unit cost rate. Supports both imperial
        and metric unit systems. Resets connectionCost to zero.

        Args:
            structure: Parent Structure object providing section info and config.
        """
        weight = structure.sec_info[self.section_type][self.size]['W']
        if structure.config.units == 'imperial':
            linear_cost = structure.config.material_imperial
            self.weightCost = self.L/12.0*linear_cost*weight # includes only linear weight cost
            self.weight = self.L/12.0*weight
        else:
            linear_cost = structure.config.material_metric
            self.weightCost = self.L*linear_cost*weight/10**6
            self.weight = self.L*weight
        self.connectionCost = 0.0