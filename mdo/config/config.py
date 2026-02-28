# ------------------------------------------------------------------
# COSTING PARAMETERS
# Default values are approximate estimates assembled from publicly
# available data, contractor guidance, and reverse-engineering of
# lump-sum costs. These are NOT project-specific rates.
# Override with your own material, fabrication, and erection rates
# for accurate results on a given project.
# ------------------------------------------------------------------

class Config:
    """Central configuration for the MDO steel building optimization pipeline.

    Stores all parameters governing analysis software selection, sizing algorithms,
    composite beam design, moment frame design, topology optimization, connection
    design, costing models, and material properties. Instantiate with defaults and
    override individual attributes as needed for each study.
    """

    def __init__(self):
        """Initialize all configuration parameters to their default values.

        Parameters are organized into sections: general program control, display,
        topology optimization, sizing constraints, seismic design, composite beam
        design, connection design, costing, loading, floor vibration, and material
        properties (both imperial and metric).
        """

        # General program parameters
        self.analysis_software = 'ETABS'
        self.multithread = False
        self.units = 'imperial'
        self.dimensionality = 3 # only matters for topology optimization stability
        self.saveCheckpoints = False
        self.checkpoint = None
        self.structure_name = 'case_study'
        self.sec_info_path = './starter_files/{}/sec_info/'.format(self.structure_name)
        self.origin_path = './starter_files/{}/model/'.format(self.structure_name)
        self.destination_path = './SAPMODEL/' # always load ANY active (checkpoint, new or eval models) in this folder
        self.moment_frame = True # Continuity considerations
        self.size_composite = True
        self.size_nonComposite = True
        self.size_frames = True
        self.size_connections = True
        self.autoLoadGen = False # Automatically generate load combinations
        self.elmSta = 51 # number of frame output stations (minimum varies, or beam-girder connections are lost)
        self.seed = 55 # random seed

        # Display design parameters
        self.renameConverged = True # Rename sections to show section, camber, studs

        # Topology optimization parameters
        self.topology = False
        self.reset_fixity = False # reset fixity (fix all frames) at every iteration
        self.vw_contribution_type = 'max'
        self.continuity_rule = 'H'
        self.fv_exp = 1
        self.dc_limit = 0.01
        self.vw_limit = 0.0
        self.iterations_without_improvement = 3
        self.min_elements_at_loaded_nodes = 2
        self.min_elements_at_nodes_2D = 3
        self.min_elements_at_nodes_3D = 3
        self.removal_rate = 0.05

        
        # General sizing parameters and constraints
        self.sizing_mode = 'interstory' # or 'displacement'
        self.max_sizing_iterations = 100
        self.stiffness_buckets = False # average out length and VW of continuous members for stiffness sizing (seems best as off for now)
        self.stiffness_design_envelope = True #envelope with current design (from previous iteration)
        self.bump_limit = 1.15 #1.15 # allowable jump in area from one stiffness section to the next (min is 1, optimal is between 1.15 and 1.20)
        self.drift_combos_limit = -1 # max number of virtual load cases (separate exceeding drift cases) per real combo
        self.size_for_stiffness = True # size for stiffness in addition to strength
        self.composite_frames = False # Consider stiffness and strength effect of composite action on moment frame beams
        self.frame_stud_rows = 2 # number of stud rows for composite frame beams (1 or 2)
        self.soft_story_beam_constraint = True # beams at stories above have lower inertia then the ones right below
        self.SC_WB_constraint = False # Strong column / weak beam constraint on the Zx
        self.column_size_constraint = True # sections below are greater than sections above for columns
        self.sidePlate_constraint = False # Sideplate column/beam compatibility requirements per Seismic Design Manual
        self.tau = 0.8 # Implies Direct Method
        self.K = 1.0 # Implies Direct Method
        self.excluded_nodes = [] #nodes excluded from drift design
        self.max_continuous_segments = 2 #maximum continuous segments (used for assigning same sections in strength and stiffness designs)
        self.max_splice_length = 2 # maximum length of splice segments (only used for counting splices)
        self.bracing_spacing = 3 # out of plane bracing beam interval for 2D frames only
        self.LTB = False # Consider the limit state of lateral tosional buckling (False if beams and frames restrained by floor system)
        self.max_LL_deflection_ratio = 360.0 # max live load deflections
        self.max_C_deflection_ratio = 360.0 # max construction loads deflections
        self.max_total_deflection_ratio = 240.0 # max DL + LL (unfactored) deflections on regular floor
        self.max_NC_deflection_ratio = 180.0 # max DL + LL (unfactored) deflections on roof and non-composite elements in general
        self.print_VW_info = True # print information about virtual work cases

        # Seismic sizing parameters
        self.R = 8.0 # seismic reduction factor
        self.If = 1.0 # seismic importance factor
        self.Cd = 5.5 # seismic inelastic displacement factor
        self.SMF = True # (highly-ductile requirements) enforce SMF seismic requirements for strength
        self.max_drift_ratio_x = 0.036 # interstory drift limit, x-direction
        self.max_drift_ratio_y = 0.037 # interstory drift limit, y-direction
        self.max_drift_ratio_z = 0.036 # interstory drift limit, z-direction
        self.max_frame_depth = 25.0 #[in]
        self.shear_factor_cases_X = ['ELFX', 'RSX'] # ELF goes first, RS second
        self.shear_factor_cases_Y = ['ELFY', 'RSY'] # ELF goes first, RS second
        self.seismic_combos_X = ['EQX', 'RS_X'] # labels of ELF and RS in the X direction (for scaling only)
        self.seismic_combos_Y = ['EQY', 'RS_Y'] # labels of ELF and RS in the Y direction (for scaling only)
        if self.size_frames:
            self.design_combos = ['1.4DEAD', '1.2DEAD+1.6LIVE', 'EQX+', 'RS_X+', 'EQX-', 'RS_X-'] # for strength and drift
            if self.dimensionality == 3:
                self.design_combos += ['EQY+', 'RS_Y+', 'EQY-', 'RS_Y-']
        else:
            self.design_combos = ['1.4DEAD', '1.2DEAD+1.6LIVE'] # for strength and drift

        self.base_shear_scaling_percentage = 0.85 # percentage of ELF to scale RS to (0.85 for ASCE 7-10, 1.0 for special seismic provisions, -1 for none)
        self.size_with_RS = False # Strength and drift based on RS only and not ELF


        # Composite sizing parameters
        self.deck_direction = 'X' #parallel to
        self.composite_constructability = True # enforce beam/girder depth constraints
        self.max_composite_depth = 25.0 # [in] maximum floor girder/beam depth, only active when composite constructability is True
        self.min_col_depth = 12.0 #[in]
        self.trib_width = 15 #ft (only for 2D lateral frames)
        self.composite_roof = False
        self.Wc = 145.0 # pcf weight of concrete (115pcf for lightweight)
        self.fpc = 3000 # psi concrete crack stress (2.5ksi for lightweight)
        self.Yc = 5.5 # in total height of slab
        self.hr = 2.5 # in height of steel deck
        self.construction_shoring = False
        self.Fu = 65.0 * 1000 # psi ultimate steel stress
        self.Asa = 0.442 # in2 stud area
        self.reinforcement_ratio = 0.002 # ratio of steel reinforcement area to concrete slab area
        self.actions = ['none', 'full', 'semi']
        self.construction_load_factor = 2.0 # ratio of factored to unfactored construction loads
        self.compositeCambers = [0.0, 0.50, 0.75, 1.0, 1.25, 1.50, 1.75, 2.0]
        self.nonCompositeCambers = [0.0, 0.50, 0.75, 1.0, 1.25, 1.50, 1.75, 2.0]

        # Connection sizing parameters
        # Shear Tab parameters
        self.shear_bolt_d = 1.0 # diameter
        self.shear_bolt_hole = 1 + 1/8 #diameter
        self.shear_bolt_Fy = 54.0 # ksi
        self.shear_bolt_Fu = 65.0 # ksi

        self.shear_plate_Fy = 36.0 #36.0 #ksi
        self.shear_plate_Fu = 58.0 #58.0 #ksi

        self.weld_strength = 70.0 #ksi

        self.shear_plate_ts = [1/4, 5/16, 3/8, 1/2, 5/8, 7/8, 1] #plate thicknesses
        self.shear_plate_welds = [3/16, 1/4, 5/16, 3/8, 1/2, 5/8, 7/8, 1] # shear plate weld thickness
        self.shear_bolt_nx = 3 # max number of bolt columns
        self.shear_bolt_ny = 8 # max number of bolt rows
        self.shear_bolt_row_space = 3 # in
        self.bolt_edge_space = 2*self.shear_bolt_d # in
        self.shear_plate_web_stiffner = True # top/bottom web stiffeners on beam-girder connection
        self.shear_plate_clearance = 5/8 #in


        # Costing parameters
        self.C0 = 220.0 # base connection cost
        self.Cb = 1.0 # penalty for crossing braces as percentage of each member's connection cost 
        self.Cw = 0.40 # standard joint cost as percentage of weight cost
        self.Cm = 0.10 # penalty for number of members as percentage of weight cost

        self.camber_cost = [65.0, 75.0] # cutoff at 1" camber
        self.material_metric = 2950.0 # [$/tonne] material cost of steel (metric)
        self.steel_density = 490.0 # [lb/ft3] density of steel
        self.splice_cost = 300.0 # $ per unit
        self.single_cope_cost = 50.0
        self.double_cope_cost = 80.0
        self.RBS_cut_cost = 100.0
        self.eta_d = 2.0 # [$/ft2] material cost of steel deck
        self.eta_plt = 2.0 # [$/lb] material cost of shear plates
        self.eta_w = 0.45 # 0.49 # [$/lb] material cost of rolled steel
        self.eta_s = 1.5 # [$/piece] material cost of studs
        self.eta_bt = 20.0 # [$/piece] material cost of bolts
        self.eta_f = 1.4 # [$/ft2] material cost of coating
        self.eta_c = 4.18 # [$/ft3] material cost of concrete (4.89 for lightweight)
        self.eta_r = 0.55 # [$/lb] material cost of reinforcement
        self.eta_st = 0.06 # 0.15 # [$/lb] transportation cost of steel
        self.eta_ct = 4.07 # [$/ft3] transportation cost of concrete
        self.eta_wld = 2.0/12 # [$/in] cost of weld material
        self.nu_wd = 0.5 #0.79 # [$/lb] labor cost of steel deck and section
        self.steel_lab_a = 0.0002 # quadratic erection labor model: cost = a*W^2 + b*W + c
        self.steel_lab_b = 0.2
        self.steel_lab_c = 80.0
        self.nu_c = 200.0 #90.0 # [$/hr] labor cost of concrete
        self.nu_sc = 50.0 #90.0 # [$/hr] labor cost of connection installation
        self.nu_wld = 50.0 # [$/hr] labor cost of weld placement
        self.nu_dr = 5.0 # [$/piece] labor cost of machine drilling of bolt holes
        self.nu_s = 3.5 # [$/piece] labor cost of shear studs
        self.nu_r = 120.0 # [$/hr] labor cost of placing reinforcement
        self.cjp_surplus = 1.2 # additional time required for CJP welds compared to fillet welds

        # Loading parameters
        self.reduceLiveBeams = True
        self.reduceLiveGirders = True
        self.reduceLiveCols = True

        # Floor vibration parameters
        self.P0 = 65.0 #lb
        self.Beta = 0.05 # damping ratio
        self.a0_g = 0.005 #0.005 # acceleration limit

        # Metric material properties
        self.E_metric = 199947.98 #N/mm2
        self.G_metric = 76903.07 #N/mm2
        self.gs_module_metric = 2000.0 #mm
        self.gravity_metric = 9810.0 # mm/s2
        self.Fy_metric = {'W':345.0,'ROUND':315.0,'SQUARE':315.0,'C':289.58,'L':289.58}


        # Imperial material properties
        self.E_imperial = 29000000.0 #psi
        self.G_imperial = 11153846.0 #psi
        self.gs_module_imperial = 78.74016 #in
        self.gravity = 386.1 # in/s2
        self.Fy_imperial = {'W':50000.0,'ROUND':46000.0,'SQUARE':46000.0,'C':42000.0,'L':42000.0}

'''LIST OF MODELING ASSUMPTIONS

- All composite (and non-frame elements) are modeled for their entire length. They are braced out of plane by the floor system and their length equals their effective length
- All moment frames are broken up into line segments whose continuity is determined by the algorithm
- The effective lengths (Lx, Ly) of columns are assumed to be the same because they are assumed to be equally braced in both directions at each story
- The effective lenths Lx, Ly of continuous (bucketed) moment frame segments are assumed to be the same across the segments

'''

