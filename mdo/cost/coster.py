import numpy as np
import collections


class Coster:
    """Fabrication cost estimator for steel building structures.

    Computes material and labor costs for composite beams, non-composite members
    (columns and moment frame elements), and steel connections (shear tabs, RBS).
    Aggregates per-member costs into structure-level summaries and maintains
    cross-iteration data for parametric studies.

    Attributes:
        sec_info: Dictionary of section property databases keyed by section type.
        config: Configuration object containing unit costs, labor rates, and design parameters.
        totalCost: Deprecated cumulative cost accumulator.
        composite_cost_summary: List of per-iteration composite cost summary dicts.
        composite_full_cost_data: List of per-iteration composite cost breakdown dicts.
        noncomposite_cost_summary: List of per-iteration non-composite cost summary dicts.
        noncomposite_full_cost_data: List of per-iteration non-composite cost breakdown dicts.
        frame_cost_summary: List of per-iteration moment frame cost summary dicts.
        frame_full_cost_data: List of per-iteration moment frame cost breakdown dicts.
        connection_cost_summary: List of per-iteration connection cost summary dicts.
        connection_full_cost_data: List of per-iteration connection cost breakdown dicts.
    """

    def __init__(self, config, sec_info):
        """Initialize the cost estimator with configuration and section properties.

        Args:
            config: Configuration object with unit costs, labor rates, and design parameters.
            sec_info: Dictionary of section property databases (e.g., W-shapes, HSS).
        """
        self.sec_info = sec_info
        self.config = config

        # Cost heuristics variables
        self.totalCost = 0.0 #DEPRECATED

        # Plot arrays
        self.composite_Ws, self.composite_Wc, self.composite_Cts, self.composite_Ctc = [], [], [], []

        # Parametric cross-iteration table arrays
        self.composite_cost_summary = []
        self.composite_full_cost_data = []
        self.noncomposite_cost_summary = []
        self.noncomposite_full_cost_data = []
        self.frame_cost_summary = []
        self.frame_full_cost_data = []
        self.connection_cost_summary = []
        self.connection_full_cost_data = []


    def _weld_labor(self, weld_size_in, length_in, cjp_factor=1.0):
        """Compute weld labor cost using quadratic deposition time model.

        Args:
            weld_size_in: Weld size in inches.
            length_in: Total weld length in inches.
            cjp_factor: Multiplier for CJP welds (default 1.0 for fillet welds).

        Returns:
            Weld labor cost in dollars.
        """
        w_mm = weld_size_in * 25.4
        length_m = length_in * 0.0254
        deposition_time = 1.2653e-2 * w_mm**2 + 1.3773e-3 * w_mm + 1.6111e-2
        return deposition_time * length_m * self.config.nu_wld * cjp_factor

    def computeConnectionCost(self, solution, node):
        """Calculate material and labor costs for a single connection design.

        Handles both shear tab and RBS (Reduced Beam Section) connection types.
        For shear tabs, computes bolt, weld, and plate costs based on the tab geometry.
        For RBS connections, additionally accounts for CJP (Complete Joint Penetration)
        weld surcharges, continuity plates, doubler plates, and RBS flange cutting costs.

        Weld labor is estimated using a quadratic cost model that converts weld size
        from inches to millimeters and computes deposition time per unit length.

        Args:
            solution: Tuple defining the connection design. For shear tabs:
                ('shear_tab', n_rows, n_cols, nb, (plate_w, plate_h, t, depth_ratio),
                (w, L), (n_sp, t_sp, w_sp, L_sp, plate_h_sp, plate_w_sp)).
                For RBS: ('RBS', RBS_designs, continuity_plate_params, cp_weld_params,
                doubler_plate_params, dp_weld_params).
            node: The node object at which the connection is located.

        Returns:
            Tuple of (result, breakdown) where result is a dict with
            'connection_material', 'connection_labor', and 'total' keys,
            and breakdown is a dict with itemized bolt/weld/plate/cut costs.
        """
        config = self.config
        ro_s = config.steel_density #[lb/ft3]

        if solution[0] == 'shear_tab':
            _, n_rows, n_cols, nb, (plate_w, plate_h, t, depth_ratio), (w, L), (n_sp, t_sp, w_sp, L_sp, plate_h_sp, plate_w_sp) = solution
            L_tot = L + L_sp
            bolt_mat = config.eta_bt * nb
            weld_mat = config.eta_wld * L_tot
            plate_mat = (plate_w * plate_h * t + plate_h_sp*plate_w_sp*t_sp*n_sp) / 12**3 * ro_s * config.eta_plt
            bolt_lab = nb/6 * config.nu_sc # assuming 6 bolts an hour
            weld_lab = self._weld_labor(w, L_tot)
            plate_lab = nb*config.nu_dr + 20*(plate_w * plate_h + n_sp + plate_h_sp * plate_w_sp) / 12**2
            rbs_cut_lab = 0.0
        else:
            _, RBS_designs, (n_cp, t_cp, plate_w_cp, plate_h_cp), (w_cp, L_cp), (n_dp, t_dp, plate_h_dp, plate_w_dp), (w_dp, L_dp) = solution
            # RBS_designs = [a, b, c, R, nb, t_p, plate_h, plate_w, w_1, w_2, L]
            # RBS_designs = [a, b, c, R, nb, t_p, plate_h, plate_w, w_w1, w_w2, Lw, wf, Lf]
            nb = sum(design[4] for design in RBS_designs)
            Lw_tot = (sum(design[10] for design in RBS_designs))
            Lf_tot = (sum(design[12] for design in RBS_designs))
            L_tot = Lw_tot + Lf_tot + L_cp + L_dp

            bolt_mat = config.eta_bt * nb
            weld_mat = config.eta_wld * L_tot
            plate_mat = config.eta_plt * (sum(design[5]*design[6]*design[7] for design in RBS_designs) + n_cp*t_cp*plate_w_cp*plate_h_cp + n_dp*t_dp*plate_w_dp*plate_h_dp) / 12**3 * ro_s

            bolt_lab = nb/6 * config.nu_sc
            plate_lab = nb*config.nu_dr + 20*(sum(design[6]*design[7] for design in RBS_designs) + n_cp*plate_w_cp*plate_h_cp + n_dp*plate_w_dp*plate_h_dp) / 12**2

            w_w1 = RBS_designs[0][8]
            w_w2 = RBS_designs[0][9]
            w_f = RBS_designs[0][11]
            cjp = config.cjp_surplus
            weld_lab = (self._weld_labor(w_w1, Lw_tot)
                      + self._weld_labor(w_w2, Lw_tot, cjp)
                      + self._weld_labor(w_f, Lf_tot, cjp)
                      + self._weld_labor(w_cp, L_cp, cjp)
                      + self._weld_labor(w_dp, L_dp, cjp))

            rbs_cut_lab = config.RBS_cut_cost*2

        breakdown = {
        'bolt_material': bolt_mat,
        'weld_material': weld_mat,
        'plate_material': plate_mat,
        'bolt_labor': bolt_lab,
        'weld_labor': weld_lab,
        'plate_labor': plate_lab,
        'cut_labor': rbs_cut_lab
        }

        connection_mat = bolt_mat + weld_mat + plate_mat
        connection_lab = bolt_lab + weld_lab + plate_lab + rbs_cut_lab
        total = connection_lab + connection_mat

        result = {
        'connection_material': connection_mat, 
        'connection_labor': connection_lab, 
        'total': total
        }

        return result, breakdown

    def determineConnectionCosts(self, structure, config):
        """Aggregate connection costs across all nodes in the structure.

        Iterates over every node's optimal connection design, separating RBS and
        shear tab contributions. Accumulates itemized cost breakdowns (bolts, welds,
        plates, cuts) and verifies that the sum of individual breakdown items matches
        the material + labor totals within a $5 tolerance. Appends results to the
        cross-iteration summary and full-cost-data lists, and prints a detailed
        breakdown to the console.

        Args:
            structure: Structure object containing all nodes and their connection designs.
            config: Configuration object (used for cost parameters via self.config).
        """
        self.RBS_material = 0.0
        self.RBS_labor = 0.0
        self.shear_tab_material = 0.0
        self.shear_tab_labor = 0.0
        self.connectionMaterial = 0.0
        self.connectionLabor = 0.0

        self.connection_cost_breakdown = collections.defaultdict(int)

        nodes = structure.nodes
        for node in nodes:
            design = nodes[node].optimalConnectionDesign
            if design is None:
                continue
            for connection in design:
                connection_type = design[connection][0][0]
                if connection_type == 'baseplate':
                    continue
                summary = design[connection][1]
                breakdown = design[connection][2]
                for key in breakdown:
                    self.connection_cost_breakdown[key] += breakdown[key]
                if connection_type == 'RBS':
                    self.RBS_material += summary['connection_material']
                    self.RBS_labor += summary['connection_labor']
                else:
                    self.shear_tab_material += summary['connection_material']
                    self.shear_tab_labor += summary['connection_labor']

        self.connectionMaterial = self.RBS_material + self.shear_tab_material
        self.connectionLabor = self.RBS_labor + self.shear_tab_labor

        assert np.abs(self.RBS_material + self.shear_tab_material + self.RBS_labor + self.shear_tab_labor - 
            sum(self.connection_cost_breakdown[key] for key in self.connection_cost_breakdown)) <= 5.0, 'ERROR: connection costs do not match'



        self.connection_full_cost_data.append(self.connection_cost_breakdown)
        self.connection_cost_summary.append({'RBS_mat': self.RBS_material, 'RBS_lab': self.RBS_labor,
            'shear_tab_mat': self.shear_tab_material, 'shear_tab_lab': self.shear_tab_labor })

        print('\n\t\t--- Detailed Connection Cost Breakdown: ---')
        for key in self.connection_cost_breakdown:
            print('\t\t\t{}: {}'.format(key, np.round(self.connection_cost_breakdown[key], 1)))
        print('\t\t\t------------------------------------------')
        print('\t\t\tConnection Material Cost: ', self.connectionMaterial, '\n\t\t\tConnection Labor Cost: ', 
            self.connectionLabor, '\n\t\t\tTotal Connection Cost: ', self.connectionMaterial + self.connectionLabor)



    def computeCompositeMemberCost(self, member, features, offspring_d = None):
        """Compute material and labor costs for a composite beam or girder member.

        Calculates costs for all components of a composite floor system member:
        steel deck, W-shape section, shear studs, fireproofing, longitudinal
        reinforcement, concrete, camber, and flange coping. Labor includes steel
        erection (quadratic model in member weight), stud welding, reinforcement
        placement, formwork, vibrating, pouring, and curing.

        Girders use a 1 ft tributary width for concrete; beams use their actual
        tributary width. Concrete volume subtracts one foot for beams to account
        for the girder web zone.

        Args:
            member: The composite member object with trib_width, parallel flag, and L.
            features: Tuple of (section, action, camber, L, n_single_studs,
                n_double_studs, deg) defining the composite design parameters.
            offspring_d: List of beam depths framing into a girder, used to determine
                single vs. double flange coping costs. None for beams.

        Returns:
            Tuple of (result, breakdown) where result is a dict with 'steel_material',
            'steel_labor', 'concrete_material', 'concrete_labor', and 'total' keys,
            and breakdown is a dict with all itemized cost components.
        """
        config = self.config
        
        assert config.units == 'imperial', 'ERROR: must define composite cost logic for metric units'
        section, action, camber, L, n_single_studs, n_double_studs, deg = features
        n_studs = n_single_studs + n_double_studs
        trib_width = member.trib_width
        ro_s = config.steel_density

        Yc = config.Yc
        hr = config.hr
        sec_info = self.sec_info['W']
        As = sec_info[section]['A']
        d = sec_info[section]['d']
        bf = sec_info[section]['bf']
        tf = sec_info[section]['tf']
        tw = sec_info[section]['tw']
        W = sec_info[section]['W'] / 12.0 #convert to [in]

        if member.parallel:
            width = trib_width
        else:
            width = 12.0 # girders are assumed to have a 1ft trib width

        Ac = (Yc - hr/2.0) * width # [in2] concrete area adjusted for cost calculations
        Acs = width * L # [in2] tributary surface area of element slab
        Af = (3*bf - 2*tw + 2*d) * L # [in2] total surface area of fireproofing and coating
        Ar = config.reinforcement_ratio * Ac # [in2] longitudinal reinforcement area 

        deck_mat = Acs * (config.eta_d / 12**2) * (hr/3.0)**0.5 # steel deck material cost (assume proportional to 3" deck)
        section_mat =  W * L * config.eta_w # steel section material cost
        steel_tr =  W * L * config.eta_st # steel section transportation cost
        stud_mat = n_studs * config.eta_s # steel studs material cost
        fireproofing_mat = Af * (config.eta_f / 12**2) # fireproofing material cost
        reinforcement_mat = Ar * L * config.eta_r  * (ro_s/ 12**3) # longitudinal reinforcement material cost
        steel_tr += Ar * L * config.eta_st  * (ro_s/ 12**3) # longitudinal reinforcement transportation cost

        flange_coping = 0
        if offspring_d not in (None, []):

            if d == offspring_d[0]:
                flange_coping += config.double_cope_cost
            else:
                flange_coping += config.single_cope_cost

            if len(offspring_d) > 1 and d == offspring_d[1]:
                flange_coping += config.double_cope_cost
            else:
                flange_coping += config.single_cope_cost


        concrete_mat = Ac * (L - 12.0 *int(member.parallel)) * (config.eta_c / 12**3) # concrete material cost
        concrete_tr = Ac * (L - 12.0 *int(member.parallel))  * (config.eta_ct / 12**3) # concrete transportation cost


        Tfw = 0.005 #[hr/ft2] formwork
        Tv = 0.002 #[hr/ft2] vibrating
        Tc = 4.6*10**-3 # [hr/ft3] curing
        Tr = 0.01 #[hr/lb] placing reinforcement
        Tp = 0.04 #[hr/ft3] pouring

        section_lab = (config.steel_lab_b*(W*L) + config.steel_lab_a*(W*L)**2) * config.nu_wd + config.steel_lab_c #steel erection

        Ccamber = 0.0
        if camber > 0.0 and camber <= 1.0:
            Ccamber = config.camber_cost[0]
        elif camber > 1.0:
            Ccamber = config.camber_cost[1]

        stud_lab = n_studs * config.nu_s # steel studs labor cost
        reinforcement_lab = config.nu_r * Tr * ro_s/(12**3)*Ar*L
        concrete_fw_lab = Tfw * (Acs/12**2) * config.nu_c # formwork labor
        concrete_v_lab = Tv * (Acs/12**2) * config.nu_c# vibrating labor
        concrete_p_lab = Tp * (Ac*L/12**3) * config.nu_c # pouring labor
        concrete_c_lab = Tc * (Ac*L/12**3) * config.nu_c # curing labor

        breakdown = {
        'deck_material': deck_mat,
        'section_material': section_mat,
        'steel_transportation': steel_tr,
        'stud_material': stud_mat,
        'fireproofing_material': fireproofing_mat,
        'reinforcement_material': reinforcement_mat,
        'concrete_material':concrete_mat,
        'concrete_transportation': concrete_tr,
        'section_labor': section_lab,
        'camber_labor': Ccamber,
        'stud_labor': stud_lab,
        'coping_labor': flange_coping,
        'reinforcement_labor': reinforcement_lab,
        'formwork_labor': concrete_fw_lab,
        'vibrating_labor': concrete_v_lab,
        'pouring_labor': concrete_p_lab,
        'curing_labor': concrete_c_lab
        }

        steel_mat = deck_mat + section_mat + stud_mat
        steel_lab = section_lab + stud_lab + Ccamber  + flange_coping + fireproofing_mat + steel_tr
        concrete_mat +=  reinforcement_mat
        concrete_lab = concrete_fw_lab + concrete_v_lab + concrete_p_lab + concrete_c_lab + reinforcement_lab + concrete_tr
        
        total = steel_mat + concrete_mat + steel_lab + concrete_lab
       

        result = {
        'steel_material': steel_mat, 
        'steel_labor': steel_lab, 
        'concrete_material': concrete_mat, 
        'concrete_labor': concrete_lab, 
        'total': total
        }

        return result, breakdown


    def computeNonCompositeMemberCost(self, member, section):
        """Compute material and labor costs for a non-composite steel member.

        Works for both moment frame elements (girders and columns) and gravity
        non-composite columns. Supports W-shape and square HSS section types.
        Computes steel material cost, transportation, fireproofing, and erection
        labor (quadratic model in member weight). Fireproofing surface area is
        calculated from section perimeter times member length. Concrete costs
        are zero since these are bare steel members.

        Args:
            member: The member object with section_type and length L.
            section: String name of the steel section (e.g., 'W14X48').

        Returns:
            Tuple of (result, breakdown) where result is a dict with 'steel_material',
            'steel_labor', 'concrete_material' (0), 'concrete_labor' (0), and 'total',
            and breakdown is a dict with itemized section, transportation, fireproofing,
            and labor costs.
        """
        config = self.config
        assert config.units == 'imperial', 'ERROR: must define noncomposite cost logic for metric units'

        sec_info = self.sec_info[member.section_type]
        L = member.L
        if member.section_type == 'W':
            d = sec_info[section]['d']
            bf = sec_info[section]['bf']
            tf = sec_info[section]['tf']
            tw = sec_info[section]['tw']
            Af = (3*bf - 2*tw + 2*d) * L # [in2] total surface area of fireproofing and coating
        elif member.section_type == 'SQUARE':
            B = sec_info[section]['B']
            H = sec_info[section]['H']
            Af = (2*B + 2*H) * L # [in2] total surface area of fireproofing and coating
        else:
            raise NotImplementedError('ERROR: section type logic undefined')

        As = sec_info[section]['A']
        W = sec_info[section]['W'] / 12.0 # convert to [lb/in]
        section_mat =  W * L * config.eta_w # steel section material cost
        steel_tr =  W * L * config.eta_st # steel section transportation cost
        fireproofing_mat = Af * (config.eta_f / 12**2) # fireproofing material cost

        steel_mat = section_mat + fireproofing_mat + steel_tr

        section_lab = (config.steel_lab_b*(W*L) + config.steel_lab_a*(W*L)**2) * config.nu_wd + config.steel_lab_c

        steel_mat = section_mat
        steel_lab = section_lab + fireproofing_mat + steel_tr

        total = steel_mat + steel_lab

        result = {
        'steel_material': steel_mat, 
        'steel_labor': steel_lab, 
        'concrete_material': 0, 
        'concrete_labor': 0, 
        'total': total
        }

        breakdown = {
        'section_material': section_mat,
        'steel_transportation': steel_tr,
        'fireproofing_material': fireproofing_mat,
        'section_labor': section_lab,
        }

        return result, breakdown



    def determineCompositeCosts(self, structure, config):
        """Sum up costs for all composite members and update summary tables.

        Iterates over all composite members in the structure, accumulating their
        steel and concrete material/labor costs and itemized breakdowns. Derives
        steel weight (Ws) and concrete weight (Wc) in kips from the cost breakdown
        using unit cost rates. Appends the aggregated summary and full breakdown
        to cross-iteration lists for parametric studies. Prints a detailed cost
        breakdown to the console.

        Args:
            structure: Structure object containing composite member designs.
            config: Configuration object with unit cost rates for back-calculating weights.
        """

        members = structure.members

        # local variables (they reset every parametric composite run)
        self.composite_cost_breakdown = collections.defaultdict(int)
        self.compositeMaterial = 0.0
        self.compositeLabor = 0.0
        self.steel_material = 0.0
        self.steel_labor = 0.0
        self.concrete_material = 0.0
        self.concrete_labor = 0.0


        for member_ID in structure.composites:
            member = members[member_ID]
            cost_summary = member.compositeDesign[1]
            cost_breakdown = member.compositeDesign[2]
            self.steel_material += cost_summary['steel_material']
            self.concrete_material += cost_summary['concrete_material']
            self.steel_labor += cost_summary['steel_labor']
            self.concrete_labor += cost_summary['concrete_labor']

            self.compositeMaterial += cost_summary['steel_material'] + cost_summary['concrete_material']
            self.compositeLabor += cost_summary['steel_labor'] + cost_summary['concrete_labor']

            for key in cost_breakdown:
                self.composite_cost_breakdown[key] += cost_breakdown[key]

        self.totalCost += self.compositeMaterial + self.compositeLabor

        self.compositeMaterial = np.round(self.compositeMaterial, 1)
        self.compositeLabor = np.round(self.compositeLabor, 1)

        # Updating Table and Plot Info
        Ws = self.composite_cost_breakdown['section_material'] / (1000.0 * config.eta_w)
        Wc = self.composite_cost_breakdown['concrete_material'] / (1000.0 * config.eta_c) * config.Wc

        self.composite_cost_summary.append({'Ws': Ws, 'Wc': Wc, 'steel_mat': self.steel_material, 'concrete_mat': self.concrete_material, 
            'steel_lab': self.steel_labor,'concrete_lab': self.concrete_labor})


        self.composite_full_cost_data.append(self.composite_cost_breakdown)

        # Printing Cost Information to Console
        print('\t\t--- Detailed Composite Cost Breakdown: ---')
        for key in self.composite_cost_breakdown:
            print('\t\t\t{} : {}'.format(key, np.round(self.composite_cost_breakdown[key], 1)))
        print('\t\t\t------------------------------------------')
        print('\t\t\tSteel Material Cost : {}\n\t\t\tSteel Labor Cost: {}\n\t\t\tTotal Steel Cost: {}\n\t\t\tConcrete Material Cost: {}\n\t\t\tConcrete Labor Cost: {}\n\t\t\tTotal Concrete Cost: {}'.format(self.steel_material, self.steel_labor, self.steel_material + self.steel_labor, self.concrete_material, self.concrete_labor, self.concrete_material + self.concrete_labor))
        print('\t\t\t------------------------------------------')
        print('\t\t\tComposite Material Cost: {}\n\t\t\tComposite Labor Cost: {}\n\t\t\tTotal Composite Cost: {}'.format(self.compositeMaterial, self.compositeLabor,
            self.compositeMaterial + self.compositeLabor))



    def determineSpliceCosts(self, structure, config, elements):
        """Determine column splice count and cost for non-composite and frame elements.

        Groups vertically continuous columns that share the same section size using
        node-level continuity data. Adjacent groups with identical sections are merged.
        Groups exceeding max_splice_length are split. The number of splices equals
        the number of inter-group boundaries plus ungrouped individual columns.

        Note: Assumes only non-composite columns and frame columns have splices.

        Args:
            structure: Structure object with members, nodes, and elevation data.
            config: Configuration object with splice_cost and max_splice_length.
            elements: List of member IDs (columns and beams) to evaluate for splices.

        Returns:
            Tuple of (n_splices, total_splice_cost).
        """
        cols = [ele for ele in elements if 'CO' in ele]
        beams = [ele for ele in elements if 'BE' in ele]

        members = structure.members
        nodes = structure.nodes


        roof_beams = [ele for ele in elements if 'BE' in ele and members[ele].centroid[-1] == structure.maxZ]

        same_sec_lists = []
        for node_ID in nodes:
            node = nodes[node_ID]
            if len(node.localContinuity) != 0 and len(np.unique([members[ele].size for ele in node.localContinuity])) == 1:
                same_sec_lists.append(list(node.localContinuity))

        for cont_list in same_sec_lists:
            for member in cont_list:
                for other_cont_list in same_sec_lists:
                    if member in other_cont_list and other_cont_list != cont_list and len(np.unique([members[ele].size for ele in other_cont_list])) == 1:
                        other_cont_list.remove(member)
                        cont_list += other_cont_list
                        same_sec_lists.remove(other_cont_list)

        aligned_cols = collections.defaultdict(list)

        for group in same_sec_lists:
            x, y = members[group[0]].centroid[0], members[group[0]].centroid[1]

            if len(group) > config.max_splice_length:
                aligned_cols[(x, y)].append(group[:4])
                aligned_cols[(x, y)].append(group[-(len(group) - 4):])
            else:
                aligned_cols[(x, y)].append(group)
            for ele in group:
                if ele in cols:
                    cols.remove(ele)


        n_splices = sum(len(aligned_cols[key]) - 1 for key in aligned_cols.keys()) + len(cols)

        return n_splices, config.splice_cost * n_splices



    def determineNonCompositeCosts(self, structure, config, elements):
        """Aggregate costs for a set of non-composite or moment frame elements.

        Works for both moment frame members and gravity non-composite columns.
        Determines whether the element set represents frames or non-composites by
        comparing against structure.frames, then accumulates costs accordingly.
        Computes splice counts and costs: for frames, based on beam count per floor;
        for non-composites, based on number of floors and column locations.
        Verifies that summed breakdown matches the material + labor total within $2.
        Appends results to the appropriate cross-iteration summary and breakdown lists,
        and prints a detailed cost report to the console.

        Args:
            structure: Structure object containing member designs and structural data.
            config: Configuration object with splice_cost and unit cost rates.
            elements: List of member IDs to cost (either structure.frames or
                structure.noncomposites).
        """
        members = structure.members

        self.steel_material = 0.0
        self.steel_labor = 0.0
        self.concrete_material = 0.0
        self.concrete_labor = 0.0

        
        if elements == structure.frames:
            frames = True
            self.frameMaterial = 0.0
            self.frameLabor = 0.0
            self.frame_cost_breakdown = collections.defaultdict(int)
        else:
            frames = False
            self.nonCompositeMaterial = 0.0
            self.nonCompositeLabor = 0.0
            self.noncomposite_cost_breakdown = collections.defaultdict(int)


        for member_ID in elements:
            member = members[member_ID]
            cost_summary = member.design[1]
            cost_breakdown = member.design[2]

            self.steel_material += cost_summary['steel_material']
            self.steel_labor += cost_summary['steel_labor']
            self.concrete_material += cost_summary['concrete_material']
            self.concrete_labor += cost_summary['concrete_labor']

            if frames:
                self.frameMaterial += cost_summary['steel_material'] + cost_summary['concrete_material']
                self.frameLabor += cost_summary['steel_labor'] + cost_summary['concrete_labor']
                for key in cost_breakdown:
                    self.frame_cost_breakdown[key] += cost_breakdown[key]

            else:
                self.nonCompositeMaterial += cost_summary['steel_material'] + cost_summary['concrete_material']
                self.nonCompositeLabor += cost_summary['steel_labor'] + cost_summary['concrete_labor']
                for key in cost_breakdown:
                    self.noncomposite_cost_breakdown[key] += cost_breakdown[key]


        

        if frames:

            n_splices = np.floor(len([ele for ele in structure.frames if 'BE' in ele])/structure.n_floors*2)

            splice_cost = config.splice_cost * n_splices
            structure.frame_n_splices = n_splices

            self.frame_cost_breakdown['splice_labor'] = splice_cost
            Ws = self.frame_cost_breakdown['section_material'] / (1000.0 * config.eta_w)
            Wc = self.frame_cost_breakdown['concrete_material'] / (1000.0 * config.eta_c) * config.Wc
            self.frame_cost_summary.append({'Ws': Ws, 'Wc': Wc, 'steel_mat': self.steel_material, 'concrete_mat': self.concrete_material, 
                'steel_lab': self.steel_labor,'concrete_lab': self.concrete_labor})

            cost_1 = np.trunc(self.frameMaterial + self.frameLabor + splice_cost)
            cost_2 = np.trunc(sum(self.frame_cost_breakdown[key] for key in self.frame_cost_breakdown))
            assert abs(cost_1 - cost_2) <= 2.0 , 'ERROR: costs do not match. {} vs {}'.format(cost_1, cost_2)

            self.frameMaterial = np.round(self.frameMaterial, 1)
            self.frameLabor = np.round(self.frameLabor, 1) + splice_cost
            self.frame_full_cost_data.append(self.frame_cost_breakdown)

            print('\n\t\t--- Detailed Frame Cost Breakdown: ---')
            for key in self.frame_cost_breakdown:
                print('\t\t\t{}: {}'.format(key, np.round(self.frame_cost_breakdown[key], 1)))
            print('\t\t\t------------------------------------------')
            print('\t\t\tSteel Material Cost : {}\n\t\t\tSteel Labor Cost: {}\n\t\t\tTotal Steel Cost: {}\n\t\t\tConcrete Material Cost: {}\n\t\t\tConcrete Labor Cost: {}\n\t\t\tTotal Concrete Cost: {}'.format(self.steel_material, self.steel_labor, self.steel_material + self.steel_labor, self.concrete_material, self.concrete_labor, self.concrete_material + self.concrete_labor))
            print('\t\t\t------------------------------------------')
            print('\t\t\tFrame Material Cost: ', self.frameMaterial, '\n\t\t\tFrame Labor Cost: ', 
                self.frameLabor, '\n\t\t\tTotal Frame Cost: ', self.frameMaterial + self.frameLabor)
        else:
            n_splices = np.floor((structure.n_floors - 1)/2)*len(structure.col_locations)
            structure.noncomposite_n_splices = n_splices
            splice_cost = config.splice_cost * n_splices
            self.noncomposite_cost_breakdown['splice_labor'] = splice_cost
            Ws = self.noncomposite_cost_breakdown['section_material'] / (1000.0 * config.eta_w)
            Wc = 0.0
            self.noncomposite_cost_summary.append({'Ws': Ws, 'Wc': Wc, 'steel_mat': self.steel_material, 'concrete_mat': self.concrete_material, 
                'steel_lab': self.steel_labor,'concrete_lab': self.concrete_labor})

            cost_1 = np.trunc(self.nonCompositeMaterial + self.nonCompositeLabor + splice_cost)
            cost_2 = np.trunc(sum(self.noncomposite_cost_breakdown[key] for key in self.noncomposite_cost_breakdown))
            assert abs(cost_1 - cost_2) <= 2.0 , 'ERROR: costs do not match. {} vs {}'.format(cost_1, cost_2)

            self.nonCompositeMaterial = np.round(self.nonCompositeMaterial, 1)
            self.nonCompositeLabor = np.round(self.nonCompositeLabor, 1) + splice_cost
            self.noncomposite_full_cost_data.append(self.noncomposite_cost_breakdown)

            print('\n\t\t--- Detailed Non-Composite Cost Breakdown: ---')
            for key in self.noncomposite_cost_breakdown:
                print('\t\t\t{}: {}'.format(key, np.round(self.noncomposite_cost_breakdown[key], 1)))
            print('\t\t\t------------------------------------------')
            print('\t\t\tNon Composite Material Cost: ', self.nonCompositeMaterial, '\n\t\t\tNon Composite Labor Cost: ', 
                self.nonCompositeLabor, '\n\t\t\tTotal Non Composite Cost: ', self.nonCompositeMaterial + self.nonCompositeLabor)



    def findDrags(self, structure):
        """Identify drag members based on floor elevation and alignment position.

        Drag members are beams that serve as collector elements, transferring lateral
        forces from the diaphragm to the lateral force resisting system. They are
        identified by their floor elevation (hardcoded per story: 15 ft, 30.5 ft,
        46 ft, 61.5 ft) and their grid-line alignment in plan (specific X or Y
        coordinates). Only non-frame beam members are considered.

        Args:
            structure: Structure object with members, nodes, and frame designations.

        Returns:
            List of member IDs identified as drag/collector elements.
        """
        members = structure.members
        nodes = structure.nodes
        drags = []
        for member_ID in members:
            member = members[member_ID]
            if member_ID in structure.frames or 'BE' not in member_ID:
                continue

            section = member.size

            Xaligned = (member.start_node.y == member.end_node.y)
            y = member.start_node.y/12.0
            x = member.start_node.x/12.0
            if member.end_node.z == 15.0*12: # first floor
                if Xaligned and (y == 21.25 or y == 31.875 or y == 151.875):
                    drags.append(member_ID)

                elif not Xaligned and (x == 22 or x == 33 or x == 55 or x == 154 or x == 352):
                    drags.append(member_ID)

            if member.end_node.z == 30.5*12: # second floor
                if Xaligned and (y == 31.875 or y == 151.875):
                    drags.append(member_ID)

                elif not Xaligned and (x == 33 or x == 55 or x == 154):
                    drags.append(member_ID)

            if member.end_node.z == 46.0*12: # third floor
                if Xaligned and (y == 21.25 or y == 31.875 or y == 151.875):
                    drags.append(member_ID)

                elif not Xaligned and (x == 33 or x == 55 or x == 154 or x == 352):
                    drags.append(member_ID)


            if member.end_node.z == 61.5*12: # third floor
                if Xaligned and (y == 31.875 or y == 84.8251 or y == 109.375 or y == 151.875):
                    drags.append(member_ID)

                elif not Xaligned and (x == 33 or x == 55 or x == 121 or x == 352):
                    drags.append(member_ID)

        return drags



    def evalCosts(self, structure, analysis, config):
        """Evaluate total building costs for composites, frames, non-composites, and connections.

        Top-level cost evaluation method that processes all member types in the structure.
        For composite members, extracts stud counts and camber from encoded member IDs
        (e.g., 'BE1[12] <0.75>' encodes 12 studs and 0.75 in camber). For frame beams,
        optionally includes composite studs based on config.composite_frames. For
        connections, determines geometry at each node and sizes shear tabs by beam depth
        category, with double-column bolt patterns for drag members. RBS connections
        are designed with hardcoded cut dimensions per beam section, continuity plates,
        and doubler plates at specific node IDs.

        Calls the individual costing methods (computeCompositeMemberCost,
        computeNonCompositeMemberCost, computeConnectionCost) for each member/node,
        then aggregates via determineCompositeCosts, determineNonCompositeCosts, and
        determineConnectionCosts.

        Args:
            structure: Structure object with all members, nodes, and categorized element lists.
            analysis: Analysis object passed to node.determineConnectionGeometry.
            config: Configuration object with all cost parameters and design settings.
        """
        sec_info = structure.sec_info
        members = structure.members

        # Composite Estimations
        for member_ID in structure.composites:
            member = members[member_ID]
            L = member.L

            camber = 0
            n_single_studs = 0
            n_double_studs = 0

            if len(member_ID.split('[')) > 1:

                n_total_studs = float(member_ID.split('[')[1].split(']')[0])

                if n_total_studs <= L/12:
                    n_single_studs = n_total_studs
                else:
                    n_double_studs = 2*np.floor(n_total_studs - L/12)
                    if n_double_studs < n_total_studs:
                        n_single_studs = np.round(L/12 - n_double_studs/2)

            if len(member_ID.split(' <')) > 1:
                camber = float(member_ID.split(' <')[1].split('>')[0])

            if member_ID in structure.girders:
                offspring_d = [sec_info['W'][members[ele].size]['d'] for ele in structure.girderOffspringBeams[member_ID]]
            else:
                offspring_d = None
            
            solution = member.size, None, camber, L, n_single_studs, n_double_studs, None
            result, breakdown = self.computeCompositeMemberCost(member, solution, offspring_d = offspring_d)
            member.compositeDesign = (solution, result, breakdown)

        self.determineCompositeCosts(structure, config)

        # Noncomposites Estimation
        for member_ID in structure.noncomposites:
            member = members[member_ID]
            section = member.size
            result, breakdown = self.computeNonCompositeMemberCost(member, section)
            member.design = (section, result, breakdown)
        
        self.determineNonCompositeCosts(structure, config, structure.noncomposites)

        # Frames Estimation
        for member_ID in structure.frames:
            member = members[member_ID]
            L = member.L
            section = member.size
            if 'BE' in member_ID:
                if config.composite_frames:
                    ns = int(int(config.frame_stud_rows) == 1) * L/12
                    nd = int(int(config.frame_stud_rows) == 2) * L/12*2
                    solution = section, None, 0, L, ns, nd, None
                else:
                    solution = section, None, 0, L, 0, 0, None
                result, breakdown = self.computeCompositeMemberCost(member, solution, offspring_d = None)
            else:
                result, breakdown = self.computeNonCompositeMemberCost(member, section)

            member.design = (section, result, breakdown)

        self.determineNonCompositeCosts(structure, config, structure.frames)

        # Connection Estimation
        nodes = structure.nodes
        drags = self.findDrags(structure)
        row_space = config.shear_bolt_row_space
        edge_space = config.bolt_edge_space
        for node_ID in nodes:
            node = nodes[node_ID]
            node.determineConnectionGeometry(structure, analysis)
            geometry = node.geometry
            
            if geometry is None:
                continue

            connection_type = geometry['type']
            if connection_type == 'baseplate':
                node.optimalConnectionDesign[('baseplate', None, None)] = [('baseplate', None, None)]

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

                    if 'W8' in beam_sec or 'W10' in beam_sec:
                        if beam in drags:
                            n_rows, n_cols, plate_w, plate_h, t, w, L = 2, 2, row_space + 2*edge_space, d_s -2*tf_p, 1/2, 3/8, 2*(d_s -2*tf_p)
                        else:
                            n_rows, n_cols, plate_w, plate_h, t, w, L = 2, 1, 2*edge_space, edge_space*2 + (n_rows-1)*row_space, 3/8, 5/16, 2*(d_s -2*tf_p)

                    elif 'W12' in beam_sec or 'W14' in beam_sec:
                        if beam in drags:
                            n_rows, n_cols, plate_w, plate_h, t, w, L = 3, 2, row_space + 2*edge_space, d_s -2*tf_p, 1/2, 3/8, 2*(d_s -2*tf_p)
                        else:
                            n_rows, n_cols, plate_w, plate_h, t, w, L = 3, 1, 2*edge_space, edge_space*2 + (n_rows-1)*row_space, 3/8, 5/16, 2*(d_s -2*tf_p)

                    elif 'W16' in beam_sec or 'W18' in beam_sec:
                        if beam in drags:
                            n_rows, n_cols, plate_w, plate_h, t, w, L = 4, 2, row_space + 2*edge_space, d_s -2*tf_p, 1/2, 3/8, 2*(d_s -2*tf_p)
                        else:
                            n_rows, n_cols, plate_w, plate_h, t, w, L = 4, 1, 2*edge_space, edge_space*2 + (n_rows-1)*row_space, 3/8, 5/16, 2*(d_s -2*tf_p)

                    elif 'W21' in beam_sec:
                        if beam in drags:
                            n_rows, n_cols, plate_w, plate_h, t, w, L = 5, 2, row_space + 2*edge_space, d_s -2*tf_p, 5/8, 1/2, 2*(d_s -2*tf_p)
                        else:
                            n_rows, n_cols, plate_w, plate_h, t, w, L = 5, 1, 2*edge_space, edge_space*2 + (n_rows-1)*row_space, 1/2, 3/8, 2*(d_s -2*tf_p)

                    elif 'W24' in beam_sec:
                        if beam in drags:
                            n_rows, n_cols, plate_w, plate_h, t, w, L = 6, 2, row_space + 2*edge_space, d_s -2*tf_p, 5/8, 1/2, 2*(d_s -2*tf_p)
                        else:
                            n_rows, n_cols, plate_w, plate_h, t, w, L = 6, 1, 2*edge_space, edge_space*2 + (n_rows-1)*row_space, 1/2, 3/8, 2*(d_s -2*tf_p)

                    elif 'W30' in beam_sec or 'W33' in beam_sec or 'W36' in beam_sec:
                        if beam in drags:
                            n_rows, n_cols, plate_w, plate_h, t, w, L = 8, 2, row_space + 2*edge_space, d_s -2*tf_p, 5/8, 1/2, 2*(d_s -2*tf_p)
                        else:
                            n_rows, n_cols, plate_w, plate_h, t, w, L = 8, 1, 2*edge_space, edge_space*2 + (n_rows-1)*row_space, 1/2, 3/8, 2*(d_s -2*tf_p)
                    else:
                        raise NotImplementedError('ERROR: section logic not defined')

                    n_sp, t_sp, w_sp, L_sp, plate_h_sp, plate_w_sp = 0, 0, 0, 0, 0, 0
                    if connection_type == 'FW-gb-1':
                        plate_h = d_p - 2*tf_p
                        plate_w = (bf_p-tw_p)/2
                        L = plate_h*2
                        n_sp, t_sp, w_sp, L_sp, plate_h_sp, plate_w_sp = 1, 3/8, w, L, plate_h, plate_w


                    solution = ('shear_tab', n_rows, n_cols, n_rows * n_cols, (plate_w, plate_h, t, np.round(plate_h/d_s, 1)), (w, L), (n_sp, t_sp, w_sp, L_sp, plate_h_sp, plate_w_sp))
                    result, breakdown = self.computeConnectionCost(solution, node)
                    node.optimalConnectionDesign[('FW_shear_tab', beam, girder)] = [solution, result, breakdown]

            elif connection_type == 'shear_tab_RBS_col':
                col = geometry['col'][0]
                col_sec = members[col].size
                col_type = members[col].section_type
                if col_type != 'W':
                    self.optimalConnectionDesign = None
                    continue
                d_p = sec_info['W'][col_sec]['d']
                tw_p = sec_info['W'][col_sec]['tw']
                tf_p = sec_info['W'][col_sec]['tf']
                bf_p = sec_info['W'][col_sec]['bf']

                for beam in geometry['FW'] + geometry['FF']:
                    beam_sec = members[beam].size
                    d_s = sec_info['W'][beam_sec]['d']
                    tf_s = sec_info['W'][beam_sec]['tf']
                    tw_s = sec_info['W'][beam_sec]['tw']
                    bf_s = sec_info['W'][beam_sec]['bf']

                    if 'W8' in beam_sec or 'W10' in beam_sec:
                        if beam in drags:
                            n_rows, n_cols, plate_w, plate_h, t, w, L = 2, 2, row_space + 2*edge_space, d_s -2*tf_p, 1/2, 3/8, 2*(d_s -2*tf_p)
                        else:
                            n_rows, n_cols, plate_w, plate_h, t, w, L = 2, 1, 2*edge_space, edge_space*2 + (n_rows-1)*row_space, 3/8, 5/16, 2*(d_s -2*tf_p)

                    elif 'W12' in beam_sec or 'W14' in beam_sec:
                        if beam in drags:
                            n_rows, n_cols, plate_w, plate_h, t, w, L = 3, 2, row_space + 2*edge_space, d_s -2*tf_p, 1/2, 3/8, 2*(d_s -2*tf_p)
                        else:
                            n_rows, n_cols, plate_w, plate_h, t, w, L = 3, 1, 2*edge_space, edge_space*2 + (n_rows-1)*row_space, 3/8, 5/16, 2*(d_s -2*tf_p)

                    elif 'W16' in beam_sec or 'W18' in beam_sec:
                        if beam in drags:
                            n_rows, n_cols, plate_w, plate_h, t, w, L = 4, 2, row_space + 2*edge_space, d_s -2*tf_p, 1/2, 3/8, 2*(d_s -2*tf_p)
                        else:
                            n_rows, n_cols, plate_w, plate_h, t, w, L = 4, 1, 2*edge_space, edge_space*2 + (n_rows-1)*row_space, 3/8, 5/16, 2*(d_s -2*tf_p)

                    elif 'W21' in beam_sec:
                        if beam in drags:
                            n_rows, n_cols, plate_w, plate_h, t, w, L = 5, 2, row_space + 2*edge_space, d_s -2*tf_p, 5/8, 1/2, 2*(d_s -2*tf_p)
                        else:
                            n_rows, n_cols, plate_w, plate_h, t, w, L = 5, 1, 2*edge_space, edge_space*2 + (n_rows-1)*row_space, 1/2, 3/8, 2*(d_s -2*tf_p)

                    elif 'W24' in beam_sec:
                        if beam in drags:
                            n_rows, n_cols, plate_w, plate_h, t, w, L = 6, 2, row_space + 2*edge_space, d_s -2*tf_p, 5/8, 1/2, 2*(d_s -2*tf_p)
                        else:
                            n_rows, n_cols, plate_w, plate_h, t, w, L = 6, 1, 2*edge_space, edge_space*2 + (n_rows-1)*row_space, 1/2, 3/8, 2*(d_s -2*tf_p)

                    elif 'W30' in beam_sec or 'W33' in beam_sec or 'W36' in beam_sec:
                        if beam in drags:
                            n_rows, n_cols, plate_w, plate_h, t, w, L = 8, 2, row_space + 2*edge_space, d_s -2*tf_p, 5/8, 1/2, 2*(d_s -2*tf_p)
                        else:
                            n_rows, n_cols, plate_w, plate_h, t, w, L = 8, 1, 2*edge_space, edge_space*2 + (n_rows-1)*row_space, 1/2, 3/8, 2*(d_s -2*tf_p)
                    else:
                        raise NotImplementedError('ERROR: section logic not defined')

                    n_sp, t_sp, w_sp, L_sp, plate_h_sp, plate_w_sp = 0, 0, 0, 0, 0, 0

                    if beam in geometry['FW']:
                        plate_w += 5/8 + (bf_p - tf_p)/2
                        n_sp, t_sp, w_sp, L_sp, plate_h_sp, plate_w_sp = 2, 1/2, 5/16, 2*2*(bf_p-tw_p)/2 - 1 - 1/8, d_p-2*tf_p,  2*2*(bf_p-tw_p)/2 - 1 - 1/8
                        solution = ('shear_tab', n_rows, n_cols, n_rows * n_cols, (np.ceil(plate_w), np.ceil(plate_h), t, np.round(plate_h/d_s, 1)), (w, L), (n_sp, t_sp, w_sp, L_sp, np.ceil(plate_h_sp), np.ceil(plate_w_sp)))
                        result, breakdown = self.computeConnectionCost(solution, node)
                        node.optimalConnectionDesign[('FW_shear_tab', beam, col)] = [solution, result, breakdown]
                    else:
                        plate_w += 5/8
                        solution = ('shear_tab', n_rows, n_cols, n_rows * n_cols, (np.ceil(plate_w), np.ceil(plate_h), t, np.round(plate_h/d_s, 1)), (w, L), (n_sp, t_sp, w_sp, L_sp, np.ceil(plate_h_sp), np.ceil(plate_w_sp)))
                        result, breakdown = self.computeConnectionCost(solution, node)
                        node.optimalConnectionDesign[('FF_shear_tab', beam, col)] = [solution, result, breakdown]

                if len(geometry['RBS']) != 0:
                    RBS_designs = []
                    for beam in geometry['RBS']:
                        beam_sec = members[beam].size
                        d = sec_info['W'][beam_sec]['d']
                        db = config.shear_bolt_d
                        bf_b = sec_info['W'][beam_sec]['bf']
                        tf_b = sec_info['W'][beam_sec]['tf']

                        if beam_sec == 'W24X62':
                            a, b, c, R = 3.625, 15.5, 1.375, 22.5
                        elif beam_sec == 'W24X84':
                            a, b, c, R = 4.625, 15.75, 1.75, 18.5
                        elif beam_sec == 'W24X103':
                            a, b, c, R = 4.5, 16.0, 1.75, 19
                        elif beam_sec == 'W24X131':
                            a, b, c, R = 6.5, 16.0, 2.625, 13.5
                        elif beam_sec == 'W24X146':
                            a, b, c, R = 6.5, 16.25, 2.625, 13.5
                        elif beam_sec == 'W24X162':
                            a, b, c, R = 6.5, 16.125, 2.625, 14


                        plate_h = d - 4*tf_b
                        plate_w = db + edge_space*2
                        t_p = 3/8 # if used as a backing bar
                        w_w1 = 3/16 # beam web plate weld thickness to col flange
                        w_w2 = 5/16 # beam web-col flange weld thickness
                        Lw = plate_h
                        wf = 5/16
                        Lf = 2*bf_b
                        RBS_designs.append((a/bf_b, b/d, c/bf_b, R, 2, t_p, plate_h, plate_w, w_w1, w_w2, Lw, wf, Lf))

                    RBS_designs = tuple(RBS_designs)
                    bf_b_max = max([sec_info['W'][members[beam].size]['bf'] for beam in geometry['RBS']])
                    tf_max = max([sec_info['W'][members[beam].size]['tf'] for beam in geometry['RBS']])
                    d_max = max([sec_info['W'][members[beam].size]['d'] for beam in geometry['RBS']])

                    t_cp = int(len(geometry['RBS']) == 1) * tf_max/2 + int(len(geometry['RBS']) != 1) * tf_max
                    plate_w_cp = (bf_p - tw_p)/2
                    plate_h_cp = (d_p - 2*tf_p)
                    n_cp = 4
                    w_cp = 5/16
                    L_cp = n_cp*(plate_h_cp + 2*plate_w_cp)

                    t_dp, n_dp, plate_h_dp, plate_w_dp, w_dp, L_dp = 0, 0, 0, 0, 0, 0
                    if node_ID in ['P2_323', 'P2_404', 'P3_152', 'P3_299', 'P2_417', 'P2_325', 'P3_303', 'P3_155', 'P4_95', 'P4_100']:
                        t_dp = 1/2
                    elif node_ID in ['P2_426', 'P3_298', 'P3_296', 'P2_330', 'P2_332', 'P2_333', 'P2_337']:
                        t_dp = 1
                    elif node_ID in [ 'P3_175', 'P3_181', 'P3_193', 'P3_204']:
                        t_dp = 1.25
                    elif node_ID in ['P3_311', 'P2_402', 'P2_400']:
                        t_dp = 7/8
                    elif node_ID in ['P4_5', 'P4_9']:
                        t_dp = 5/8
                    elif node_ID in ['P4_36']:
                        t_dp = 3/8
                    elif node_ID in ['P4_91', 'P4_62']:
                        t_dp = 3/4

                    if t_dp != 0:
                        n_dp = 1
                        plate_h_dp = d_max - 2*tf_max
                        plate_w_dp = d_p - 2*tf_p
                        w_dp = 5/16
                        L_dp = n_dp * 2*plate_h_dp

                    

                    solution = ('RBS', RBS_designs, (n_cp, t_cp, plate_w_cp, plate_h_cp), (w_cp, L_cp), (n_dp, t_dp, plate_h_dp, plate_w_dp), (w_dp, L_dp))
                    result, breakdown = self.computeConnectionCost(solution, node)
                    beam1 = geometry['RBS'][0]
                    beam2 = None
                    if len(geometry['RBS']) > 1:
                        beam2 = geometry['RBS'][1]
                    node.optimalConnectionDesign[('RBS', beam1, beam2, col)] = [solution, result, breakdown]

        self.determineConnectionCosts(structure, config)