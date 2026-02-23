import os
import sys
import comtypes.client
import numpy as np
import collections
import warnings

class Analysis:
    """Wrapper around the SAP2000/ETABS COM API for structural analysis.

    Manages the connection to a running SAP2000 or ETABS instance (or launches
    a new one), and provides methods to initialize models, run analyses, extract
    member forces and node displacements, perform interstory drift checks, and
    create virtual load cases for the virtual work sizing algorithm.

    Attributes:
        obj: The top-level SAP2000/ETABS COM API object.
        SM: The SapModel interface used for all API calls.
        path: File path to the currently open model.
        elmSta: Number of output stations per element.
        initialComboList: Load combination names present in the model at initialization.
        caseList: Load case names initially flagged to run.
        seismicCases: Filtered list of seismic load case names.
        virtualLoadCases: Names of virtual load cases created for drift sizing.
        frequency: Fundamental modal frequency from the most recent analysis (Hz).
        governing_combos: Drift-exceeding combination data used by the sizing algorithm.
        topology_combos: Combination data used by the topology ranking function.
        node_displacements: Per-node displacement results keyed by node ID.
        ELF_displacements: Equivalent Lateral Force displacement results keyed by (direction, node).
        RS_displacements: Response Spectrum displacement results keyed by (direction, node).
        ELF_combos: Combo names that include an ELF load case.
        RS_combos: Combo names that include a Response Spectrum load case.
        non_RS_combos: Combo names that do not include a Response Spectrum load case.
        envelope_map: Per-member governing D/C ratio, case, and station from steel design.
        virtual_forces: Virtual work member forces keyed by load case name.
    """

    def __init__(self, config):
      """Connect to or launch a SAP2000/ETABS instance via the COM API.

      Attempts to attach to an already-running instance of the analysis
      software. If no running instance is found, or if multithreading is
      enabled, a new instance is created and started. The program path can
      be overridden with the SAP2000_PATH or ETABS_PATH environment variable.

      Args:
          config: Configuration object with attributes ``analysis_software``
              ('SAP2000' or 'ETABS') and ``multithread`` (bool).
      """
      if config.analysis_software == 'SAP2000':
        ProgramPath = os.environ.get('SAP2000_PATH', 'C:/Program Files/Computers and Structures/SAP2000 21/SAP2000.exe')
      elif config.analysis_software == 'ETABS':
        ProgramPath = os.environ.get('ETABS_PATH', 'C:/Program Files/Computers and Structures/ETABS 18/ETABS.exe')
      else:
        raise ValueError('ERROR: no installation found for specified analysis software')

      try:
          #get the active AnalysisObject
          attachToInstance = True
          if config.analysis_software == 'SAP2000':
            mySapObject = comtypes.client.GetActiveObject("CSI.SAP2000.API.SapObject")
          elif config.analysis_software == 'ETABS':
            mySapObject = comtypes.client.GetActiveObject("CSI.ETABS.API.ETABSObject")

      except (OSError, comtypes.COMError):
          attachToInstance = False
          print("No running instance of the program found - starting new instance")
          pass
      if not attachToInstance or config.multithread:
          #create API helper object
          if config.analysis_software == 'SAP2000':
            helper = comtypes.client.CreateObject('SAP2000v1.Helper')
            helper = helper.QueryInterface(comtypes.gen.SAP2000v1.cHelper)
          elif config.analysis_software == 'ETABS':
            raise NotImplementedError('ETABS is buggy when loading a closed model')
            helper = comtypes.client.CreateObject('ETABSv1.Helper')
            helper = helper.QueryInterface(comtypes.gen.ETABSv1.cHelper)
          mySapObject = helper.CreateObject(ProgramPath)
          mySapObject.ApplicationStart()
      self.obj = mySapObject
      self.SM = mySapObject.SapModel


    def initialize(self, config, path):
      """Open a model file and configure analysis/design settings.

      Opens the specified SAP2000/ETABS model file, sets the unit system,
      defines element and node groups (SUPPORTNODES, FRAMES,
      NONCOMPOSITE_GRAVITY, COMPOSITE_GRAVITY), configures output stations,
      sets AISC 360-10 steel design preferences (OCBF, Seismic Category D,
      LRFD), reads the initial load combinations and cases, verifies that
      required gravity combos exist, and detects seismic load cases.

      Args:
          config: Configuration object with attributes including
              ``analysis_software``, ``units``, ``elmSta``, and
              ``excluded_nodes``.
          path: Absolute file path to the SAP2000 .sdb or ETABS .EDB model.
      """
      SM = self.SM
      self.path = path
      SM.File.OpenFile(self.path)
      SM.SetModelIsLocked(False)
      if config.units == 'metric':
        SM.SetPresentUnits(9) #unit: N, mm, C
      else:
        SM.SetPresentUnits(1) #unit: lb, in, F

      SM.GroupDef.SetGroup("SUPPORTNODES")
      # color formula: R + G * 265 + B * 256**2 (RGB 0-255)
      SM.GroupDef.SetGroup("FRAMES", 255) # red
      SM.GroupDef.SetGroup("NONCOMPOSITE_GRAVITY", 255*256) # green
      SM.GroupDef.SetGroup("COMPOSITE_GRAVITY", 255*256**2) # blue

      self.elmSta = config.elmSta
      if config.analysis_software == 'SAP2000':
        # Hotfix: ensure all section names are capitalized
        for section in SM.PropFrame.GetNameList()[1]:
            SM.PropFrame.ChangeName(section, section.upper())
        SM.DesignSteel.setComboAutoGenerate(False) # Autogenerated Strength Combos
        
        SM.DesignSteel.AISC360_10.SetPreference(1, 5) # OCBF
        SM.DesignSteel.AISC360_10.SetPreference(2, 4) # Seismic category D
        SM.DesignSteel.AISC360_10.SetPreference(3, 1) # LRFD
      else:
        SM.DesignSteel.SetCode('AISC 360-10')

      


      self.initialComboList = SM.RespCombo.GetNameList()[1]  # NOTE: lateral combos are generated automatically later

      self.caseList = SM.Analyze.GetRunCaseFlag()[1] # Assuming all load cases are initially set to run

      assert ('1.4DEAD' in self.initialComboList and '1.2DEAD+1.6LIVE' in self.initialComboList), 'ERROR: one of 1.4DEAD or 1.2DEAD+1.6LIVE missing from combos'
      
      # Check if seismic load cases are defined (the combos are generated later automatically)
      self.seismicCases = list(filter(lambda x: 'quake' in x.lower() or 'eq' in x.lower() or 'elf' in x.lower(), self.caseList))
      if len(self.seismicCases) == 0:
        print('----> WARNING: No seismic load cases defined\n')
      

      self.virtualLoadCases = []
      self.frequency = float('inf')
      SM.File.Save()
      SM.SetModelIsLocked(False)


    def find_symmetric_combos(self, combos, structure, config):
      """Generate symmetric load combinations by mirroring each combo with opposite sign.

      For each input combo, produces a mirror image by negating the lateral
      force and displacement components and flipping the sign indicator
      ('+' to '-' or vice versa). This accounts for bidirectional lateral
      loading in the drift-based sizing algorithm.

      Args:
          combos: List of combo tuples, where each tuple contains node pair,
              case name, ratio, displacement components, target drift, sign,
              and drift value.
          structure: Structure object (unused, reserved for interface
              consistency).
          config: Configuration object (unused, reserved for interface
              consistency).

      Returns:
          List of combo tuples with the original and mirrored entries
          interleaved.
      """
      symmetric_combos = []
      for combo in combos:
        symmetric_combos.append(combo)
        sign = '+'
        if combo[7] == '+':
          sign = '-'
        symmetric_combos.append([combo[0], combo[1], -combo[2], (-combo[3][0], -combo[3][0]), (-combo[4][0], -combo[4][0]), combo[5], combo[6], sign, -combo[8]])
      return symmetric_combos

    def filter_governing_combos(self, combos, structure, config):
      """Limit the number of drift-governing combos per load case.

      Caps how many governing combos are retained for each unique load case
      name (combo[1]) to ``config.drift_combos_limit``. This prevents the
      virtual work algorithm from creating an excessive number of virtual
      load cases when many stories exceed the drift limit under the same
      lateral case. A limit of -1 means no filtering.

      Args:
          combos: List of governing combo tuples, pre-sorted by exceedance
              ratio (descending).
          structure: Structure object (unused, reserved for interface
              consistency).
          config: Configuration object with ``drift_combos_limit`` attribute.

      Returns:
          Filtered list of combo tuples.
      """
      if config.drift_combos_limit == -1:
        return combos

      accounted = []
      filtered_combos = []
      
      for combo in combos:
        if accounted.count(combo[1]) < config.drift_combos_limit:
          filtered_combos.append(combo)
          accounted.append(combo[1])

      return filtered_combos

    def drift_check(self, config, structure, utility):
      """Check interstory drifts against allowable limits and identify exceeding combos.

      Iterates over all interstory node pairs (top/bottom) and computes the
      differential displacement in each horizontal direction from the stored
      ``node_displacements``. Compares against the allowable drift ratio
      (``config.max_drift_ratio_x``, ``config.max_drift_ratio_y``) times the
      story height. When Response Spectrum analysis is active, the allowable
      drift is relaxed by the ELF-to-RS displacement ratio so that the ELF
      virtual work governs sizing instead of the RS directly.

      For each exceeding pair, a governing combo entry is created containing
      the node pair, combo name, exceedance ratio, unit displacement vectors
      at the top and bottom nodes, target drift magnitude, and actual drift.
      These entries are sorted by exceedance ratio and filtered by
      ``filter_governing_combos``.

      Sets ``utility.sizing_converged = True`` when no drifts are exceeded.

      Args:
          config: Configuration object with drift limits, exclusion lists,
              and RS/ELF sizing flags.
          structure: Structure object containing nodes, interstory dependencies,
              and a ``determineVolume`` method.
          utility: Utility object that tracks sizing iteration count,
              convergence state, and algorithm info history.
      """
      nodes = structure.nodes
      self.governing_combos = [] # Only used in the sizing algorithm for exceeding story displacements/ interstory drift
      self.topology_combos = [] #  Only used in the topology ranking function
      assert structure.interstoryDependencies is not None, 'No Interstory Dependencies to be found'
      for pair in structure.interstoryDependencies:
        top, bottom = pair[0], pair[1]
        if top in config.excluded_nodes or bottom in config.excluded_nodes:
          continue

        top_combos = list(map(lambda x: x[0], self.node_displacements[top]))
        bottom_combos = list(map(lambda x: x[0], self.node_displacements[bottom]))

        assert top_combos == bottom_combos, 'Top node combos are different or in different order than bottom node combos'


        hz = nodes[top].z - nodes[bottom].z
        for i in range(len(self.node_displacements[top])):
          combo = self.node_displacements[top][i][0]
          u1_t = float(np.around(self.node_displacements[top][i][1]*100.0, 0)/100.0)
          u2_t = float(np.around(self.node_displacements[top][i][2]*100.0, 0)/100.0)
          u1_b = float(np.around(self.node_displacements[bottom][i][1]*100.0, 0)/100.0)
          u2_b = float(np.around(self.node_displacements[bottom][i][2]*100.0, 0)/100.0)

          # maximum differential displacement (max_drift * story height)
          max_dx = hz * config.max_drift_ratio_x 
          max_dy = hz * config.max_drift_ratio_y

          direction = int('X+' in combo)*'X+' + int('Y+' in combo)*'Y+' + int('X-' in combo)*'X-' + int('Y-' in combo)*'Y-'

          # Do not consider RS combos directly, scale (reduce) the ELF instead accordingly
          if combo in self.ELF_combos and config.size_with_RS and config.base_shear_scaling_percentage != -1:
            max_dx *=  max(1.0, abs((float(self.ELF_displacements[(direction, top)][1]) + 0.001) / (float(self.RS_displacements[(direction, top)][1]) + 0.001)))
            max_dy *=  max(1.0, abs((float(self.ELF_displacements[(direction, top)][2]) + 0.001) / (float(self.RS_displacements[(direction, top)][2]) + 0.001)))
          elif combo in self.RS_combos:
            continue

          target_drift = 0.0
          ratio = 0.0
          dx = 0.0
          dy = 0.0
          if abs(u1_t - u1_b) > max_dx:
            dx = u1_t - u1_b
            ratio += (dx / max_dx)**2
          if abs(u2_t - u2_b) > max_dy:
            dy = u2_t - u2_b
            ratio += (dy / max_dy)**2

          ratio = np.sqrt(ratio)
          drift = np.sqrt(dx**2 + dy**2)

          if ratio >= 1.01:
            D_target_ix = np.argmax([abs(dx)/max_dx, abs(dy)/max_dy])
            D_target = np.array([dx, dy])[D_target_ix]
            D_max = np.array([max_dx, max_dy])[D_target_ix]
            target_drift = np.sqrt((D_max*dx/D_target)**2 + (D_max*dy/D_target)**2)

            if target_drift < D_max - 0.01:
              raise ValueError(
                'Target drift too low: combo={}, target={:.4f}, D_max={:.4f}, '
                'dx={:.4f}, dy={:.4f}, max_dx={:.4f}, max_dy={:.4f}, ratio={:.4f}'
                .format(combo, target_drift, D_max, dx, dy, max_dx, max_dy, ratio))

            ut_norm = np.linalg.norm([u1_t, u2_t], ord=2, keepdims = False)
            ub_norm = np.linalg.norm([u1_b, u2_b], ord=2, keepdims = False)

            if ut_norm != 0:
              vx_top = u1_t / ut_norm
              vy_top = u2_t / ut_norm
            else:
              vx_top = vy_top = 0

            if ub_norm != 0:
              vx_bot = u1_b / ub_norm
              vy_bot = u2_b / ub_norm
            else:
              vx_bot = vy_bot = 0
            
            res_norm_t = np.linalg.norm([vy_top, vx_top], ord=2, keepdims=False)
            eps = 0.01
            assert res_norm_t <= 1.0 + eps and res_norm_t >= 1.0 - eps, 'ERROR: resulting virtual drift vector does not have a norm of 1'

            self.governing_combos.append([(top, bottom), combo, ratio, (vx_top, vx_bot), (vy_top, vy_bot), 0.0, target_drift, drift])

      # TODO: write topology combo logic for interstory drifts
      self.topology_combos = None
      
      print('\ttotal number of stiffness exceeding combos: ', len(self.governing_combos))
      if len(self.governing_combos) > 0:
        utility.frame_algorithm_info.append([utility.sizing_iteration, len(self.governing_combos), self.governing_combos[0][2], structure.determineVolume()])
        self.governing_combos = sorted(self.governing_combos, key=lambda x: x[2], reverse = True)
        self.governing_combos = self.filter_governing_combos(self.governing_combos, structure, config)
        if config.print_VW_info:
          print('\ttop drift exceedance ratio: {0:3.2f} \tdrift: {1:3.2f} \ttop case: {2} \tnode: {3} \ttarget: {4:3.2f}'.format(self.governing_combos[0][2], 
            self.governing_combos[0][7], self.governing_combos[0][1], self.governing_combos[0][0], self.governing_combos[0][6]))
      else:
        utility.sizing_converged = True
        utility.frame_algorithm_info.append([utility.sizing_iteration, 0 , 1, structure.determineVolume()])

    def generateVirtualCases(self, SM, config):
      """Create virtual load cases in the model for drift-exceeding combinations.

      For each governing or topology combo, creates unit load patterns in the
      SAP2000/ETABS model representing the virtual displacement field at the
      drift-exceeding nodes. In ``interstory`` sizing mode, separate top and
      bottom load patterns are created for each node pair. If the virtual load
      case already exists (from a previous iteration), it is simply re-enabled
      for analysis rather than recreated.

      The generated load case names are appended to ``self.virtualLoadCases``
      so they can be cleaned up before the next analysis run.

      Args:
          SM: The SapModel COM interface.
          config: Configuration object with ``sizing_mode`` and ``topology``
              attributes.
      """
      if len(self.governing_combos) != 0:
        case_list = self.governing_combos
      elif len(self.governing_combos) == 0 and config.topology:
        case_list = self.topology_combos
      else:
        case_list = []

      existingCases = SM.Analyze.GetRunCaseFlag()[1]
      for case in case_list:
        node = case[0]
        combo = case[1]
        if config.sizing_mode == 'interstory':
          comboNameTop = '{}_{}'.format(node[0], combo)
          comboNameBot = '{}_{}'.format(node[1], combo)
          comboName = '{}_{}_{}'.format(node[0], node[1], combo)
          if comboNameTop in existingCases and comboNameBot in existingCases:
            SM.Analyze.SetRunCaseFlag(comboNameTop, True)
            SM.Analyze.SetRunCaseFlag(comboNameBot, True)
          else:
            u1 = case[3]
            u2 = case[4]
            u3 = case[5]
            SM.LoadPatterns.Add(comboNameTop, 1)
            SM.LoadPatterns.Add(comboNameBot, 1)
            SM.PointObj.SetLoadForce(node[0], comboNameTop, [u1[0], u2[0], u3, 0, 0, 0], Replace = True) # top
            SM.PointObj.SetLoadForce(node[1], comboNameBot, [u1[1], u2[1], u3, 0, 0, 0], Replace = True) # bot
          self.virtualLoadCases.append(comboNameTop)
          self.virtualLoadCases.append(comboNameBot)
        else:
          if comboName in existingCases:
            SM.Analyze.SetRunCaseFlag(comboName, True)
          else:
            u1 = case[3]
            u2 = case[4]
            u3 = case[5]
            SM.LoadPatterns.Add(comboName, 1)          
            print('\tcreating virtual load case', comboName)
            SM.PointObj.SetLoadForce(node, comboName, [u1, u2, u3, 0, 0, 0], Replace = True)
          self.virtualLoadCases.append(comboName)

    
    def run(self, utility, config, structure, eleGroups = ['FRAMES', 'COMPOSITE_GRAVITY', 'NONCOMPOSITE_GRAVITY'], combos = 'all', autoComboGen = False):
      """Run the structural analysis and extract all results.

      This is the main analysis driver. It performs the following sequence:

      1. Removes previous virtual load cases and resets the model lock.
      2. Synchronizes the SAP2000/ETABS model with the current member sizes,
         end releases, composite stiffness modifiers, and output stations.
      3. Sets the solver to multi-threaded mode and configures load case run
         flags.
      4. Runs the linear static (and modal) analysis.
      5. Extracts the fundamental modal period/frequency.
      6. Retrieves node displacements for all specified combos, applying
         seismic amplification factors (Cd/If) to ELF and RS combos.
      7. Computes ELF-to-RS base shear scaling factors and applies them to
         Response Spectrum combo scale factors in the model.
      8. After iteration 2, performs the interstory drift check and, if
         drifts are exceeded, creates virtual load cases and reruns.
      9. Runs AISC 360-10 steel design checks and extracts summary D/C
         ratios per member (``envelope_map``).
      10. Extracts member forces (P, V2, V3, T, M2, M3) from the governing
          combo for each member and from virtual load cases for frame
          elements, storing them in ``virtual_forces``.

      Args:
          utility: Utility object tracking iteration count, convergence, and
              color maps for W-shape visualization.
          config: Configuration object with unit system, design combos,
              seismic parameters (If, Cd, R, gravity), RS scaling settings,
              and sizing flags.
          structure: Structure object containing members, frames, critical
              nodes, and ground nodes.
          eleGroups: List of element group names to include in the steel
              design check. Defaults to ['FRAMES', 'COMPOSITE_GRAVITY',
              'NONCOMPOSITE_GRAVITY'].
          combos: List of combo names to analyze, or 'all' to use
              ``config.design_combos``, or None to skip result extraction.
          autoComboGen: If True, enables automatic lateral combo generation
              in SAP2000's steel design module.
      """
      sizing_iteration = utility.sizing_iteration
      SM = self.SM
      SM.SetModelIsLocked(False)
      warnings.filterwarnings("error")
      
      if config.units == 'metric':
        SM.SetPresentUnits(9) #unit: N, mm, C
      else:
        SM.SetPresentUnits(1) #unit: lb, in, F

      # 0 -standard solver, 1 -advanced solver, 2 -multithreaded
      # 0 -auto, 1 -GUI process, 2 -separate process
      # true -32 bit only, false -64 bit
      SM.Analyze.SetSolverOption_1(2, 0, False)

      # Auto-generate lateral load combos (needed for frame analyses)
      if config.analysis_software == 'SAP2000':
        if autoComboGen:
          SM.DesignSteel.SetComboAutoGenerate(True)
        else:
          SM.DesignSteel.SetComboAutoGenerate(False)


      for case in self.virtualLoadCases:
        SM.LoadCases.Delete(case)
        SM.LoadPatterns.Delete(case)
      self.virtualLoadCases = []

      # Ensure all members in the structure are present in the model
      members = structure.members
      for member_ID in members:
        member = members[member_ID]
        size = member.size
        SM.FrameObj.SetSection(member_ID, size)
        SM.FrameObj.SetGroupAssign(member_ID, members[member_ID].group)
        start = member.start_node.ID
        end = member.end_node.ID
        SM.FrameObj.AddByPoint(start, end, '', size, member_ID)
        SM.FrameObj.SetSection(member_ID, size)




      for member_ID in members:
        member = members[member_ID]
        if member.section_type != 'W':
          continue
        
        size = member.size
        props = SM.PropFrame.GetISection(size)
        color = utility.W_colors[size]
        SM.PropFrame.SetISection(size, props[1], props[2], props[3], props[4], props[5], props[6], props[7], color)

      for member_ID in members:
        member = members[member_ID]
        SM.FrameObj.SetOutputStations(member_ID, MyType = 1, MaxSegSize = member.L/(self.elmSta), MinSections = self.elmSta, ItemType = 0)


      # Changing fixity for all members regardless of whether changed or not
      for member_ID in members:
        member = members[member_ID]
        startValue = [0, 0, 0, 0, 0, 0]
        endValue = [0, 0, 0, 0, 0, 0]
        ii = [member.PI, member.V2I, member.V3I, member.TI,member.M2I, member.M3I]
        jj = [member.PJ, member.V2J, member.V3J, member.TJ, member.M2J, member.M3J]
        SM.FrameObj.SetReleases(member_ID, ii, jj, startValue, endValue)


      # Adjusting the stiffness modifiers for the composite frame beams
      if sizing_iteration > 0:
        for member_ID in structure.frames:
          if 'BE' in member_ID:
            member = members[member_ID]
            Ix_modifier = member.composite_frame_Ix[member.size][1]
            SM.FrameObj.SetModifiers(member_ID, [1, 1, 1, 1, 1, Ix_modifier, 1, 1], 0)

      # Set End Length Offset for frames
      SM.FrameObj.SetEndLengthOffset('FRAMES', AutoOffset = True, Length1 = 0, Length2 = 0, RZ = 1.0, ItemType = 1)



      # Run the analysis
      # Clear (set to do not run) all non-relevant load cases for speed improvement
      for activeCase in SM.Analyze.GetRunCaseFlag()[1]:
        if activeCase not in self.caseList:
          SM.Analyze.SetRunCaseFlag(activeCase, False)

      SM.File.Save()
      SM.Analyze.RunAnalysis()

      # Retrieve the modal frequency
      SM.Results.Setup.DeselectAllCasesAndCombosForOutput()
      SM.Results.Setup.SetCaseSelectedForOutput("MODAL")


      try:
        results = SM.Results.ModalPeriod()
        numberResults = results[0]
        self.frequency = results[5][0]
        print('\tPERIOD: {0:2.2f}s'.format(1.0/self.frequency))
      except (IndexError, TypeError):
        print('WARNING: Could not retrieve modal period — skipping frequency check')
        self.frequency = 1e-8

      # Retrieve node displacements
      node_ID = []
      combonames = []
      U1 = []
      U2 = []
      U3 = []
      R1 = []
      R2 = []
      R3 = []

      SM.Results.Setup.DeselectAllCasesAndCombosForOutput()

      if combos is None:
        print('ANALYSIS []')
        return
      else:
        if combos == 'all':
          combos = config.design_combos
      numberCombos = len(combos)

      print('ANALYSIS {}'.format(combos))
      

      linear_load_cases = list(SM.LoadCases.GetNameList(CaseType = 1)[1])
      ELF_cases = list(filter(lambda x: 'quake' in x.lower() or 'eq' in x.lower() or 'elf' in x.lower(), linear_load_cases))
      try:
        RS_load_cases = list(SM.LoadCases.GetNameList(CaseType = 4)[1])
      except (IndexError, TypeError):
        RS_load_cases = []
        print('WARNING: No Response Spectrum Load Cases Defined')
      assert len(ELF_cases) > 0 or len(RS_load_cases) == 0, 'ERROR: no ELF cases defined to compare RS cases with'

      # Retrieve node reactions for ELF and RS load cases and compute scaling factors
      base_shears_X = collections.defaultdict(float)
      base_shears_Y = collections.defaultdict(float)

      if len(RS_load_cases) != 0:
        SM.Results.Setup.DeselectAllCasesAndCombosForOutput()
        for case in (ELF_cases + RS_load_cases):
          SM.Results.Setup.SetCaseSelectedForOutput(case)

        results = SM.Results.BaseReact()
        for i in range(results[0]):
          case = results[1][i]
          factor = 1.0
          if case in RS_load_cases:
            factor = config.If * config.gravity / config.R
          base_shears_X[case] = np.abs(results[4][i]) * factor
          base_shears_Y[case] = np.abs(results[5][i]) * factor

        shear_factor_X = 1.0
        shear_factor_Y = 1.0

        # ELF/RS ratio: equivalent static / dynamic response spectrum scaling factor (to 100%)
        if len(config.shear_factor_cases_X) != 0 and config.base_shear_scaling_percentage != -1:
          shear_factor_X = np.abs(base_shears_X[config.shear_factor_cases_X[0]] / base_shears_X[config.shear_factor_cases_X[1]]) * config.base_shear_scaling_percentage

        if len(config.shear_factor_cases_Y) != 0 and config.dimensionality == 3 and config.base_shear_scaling_percentage != -1:
          shear_factor_Y = np.abs(base_shears_Y[config.shear_factor_cases_Y[0]] / base_shears_Y[config.shear_factor_cases_Y[1]]) * config.base_shear_scaling_percentage

        print('\tShear factor X: {0:5.2f}\n\tShear factor Y: {1:5.2f}'.format(shear_factor_X, shear_factor_Y))



      SM.Results.Setup.DeselectAllCasesAndCombosForOutput()
      for j in range(numberCombos):
        SM.Results.Setup.SetComboSelectedForOutput(combos[j]) 

      # Ensure seismic response spectrum combos are scaled correctly by (I, g, R, shear_factor)
      # NOTE: this only scales the forces, displacements must be scaled too
      # NOTE: do NOT use any scaling at all in SAP2000 or ETABS (use 1 for all RS load cases and combos)
      self.RS_combos = []
      self.ELF_combos = []
      for combo in combos:
        combocases = SM.RespCombo.GetCaseList(combo)[2]
        factors = SM.RespCombo.GetCaseList(combo)[3]
        for elf_case in ELF_cases:
          if elf_case in combocases:
            self.ELF_combos.append(combo)
        for RS_case in RS_load_cases:
          if RS_case in combocases:
            self.RS_combos.append(combo)
            if 'x' in RS_case.lower():
              new_factor = config.If * config.gravity / config.R * shear_factor_X
            elif 'y' in RS_case.lower():
              new_factor = config.If * config.gravity / config.R * shear_factor_Y
            else:
              new_factor = config.If * config.gravity / config.R

            ix = combocases.index(RS_case)
            new_factors = list(factors)
            new_factors[ix] = new_factor
            for i, _ in enumerate(combocases):
              sign = (int('+' in combo) - int('-' in combo))
              SM.RespCombo.SetCaseList(combo, 0, combocases[i], new_factors[i]*sign)
              
      
      self.non_RS_combos = [c for c in combos if c not in self.RS_combos]

      SM.SelectObj.ClearSelection()
      SM.PointObj.SetSelected("All", True, 1)
      results = SM.Results.JointDispl("", 3)

      self.ELF_displacements = collections.defaultdict(list)
      self.RS_displacements = collections.defaultdict(list)
      self.node_displacements = collections.defaultdict(list)
      for i in range(results[0]):
        name = results[3][i]
        step_type = results[4][i] # 'Min', 'Max', 'Single Value'

        if step_type == 'Min':
          continue

        node_ID.append(results[1][i])
        combonames.append(name)
        scale = 1.0

        # [I, g, R, shear factor] aleady accounted for when scaling combo force outputs
        if name in self.RS_combos or name in self.ELF_combos:
          scale = config.Cd / config.If

        U1.append(results[6][i] * scale)
        U2.append(results[7][i] * scale)
        U3.append(results[8][i] * scale)
        R1.append(results[9][i])
        R2.append(results[10][i])
        R3.append(results[11][i])

        direction = int('X+' in name)*'X+' + int('Y+' in name)*'Y+' + int('X-' in name)*'X-' + int('Y-' in name)*'Y-'

        if name in self.ELF_combos:
          self.ELF_displacements[(direction, results[1][i])] = np.array([name, results[6][i] * scale, results[7][i] * scale])
        elif name in self.RS_combos:
          self.RS_displacements[(direction, results[1][i])] = np.array([name, results[6][i] * scale, results[7][i] * scale])

        if name not in self.RS_combos and (results[1][i] in structure.criticalNodes or results[1][i] in structure.groundNodes):
          self.node_displacements[results[1][i]].append([name, results[6][i] * scale, results[7][i] * scale, results[8][i] * scale])

      if self.RS_combos != []:
        assert len(np.unique(combonames)) == numberCombos, 'ERROR: number of expected combos does not match output. Check combo RUN options.'

      # Check if drifts are exceeded on the base combos, and if so apply virtual load cases and rerun the analysis
      if sizing_iteration > 2:
        self.drift_check(config, structure, utility)
        SM.SetModelIsLocked(False)
        self.generateVirtualCases(SM, config)
        SM.File.Save()
        SM.Analyze.RunAnalysis()


      # Retrieve member forces for all load cases
      elmSta = self.elmSta
      frame_IDs = []
      load_case = []
      P_VW = []
      V2_VW = []
      M2_VW = []
      M3_VW = []
      T_VW = []
      self.virtual_forces = collections.defaultdict(list)

      maxP = []
      maxT = []
      maxV2 = []
      maxM2 = []
      maxM3 = []
      combonames = []



      for i, combo in enumerate(combos):
        SM.DesignSteel.SetComboStrength(combo, False) # reset
        if (config.size_with_RS and combo in self.ELF_combos) or (not config.size_with_RS and combo in self.RS_combos):
          SM.DesignSteel.SetComboStrength(combo, False)
        else:
          SM.DesignSteel.SetComboStrength(combo, True)

      # set the right groups for steel design and result output
      SM.DesignSteel.SetGroup('ALL', False)
      SM.DesignSteel.SetGroup('All', False)
      SM.DesignSteel.SetGroup('FRAMES', False)
      SM.DesignSteel.SetGroup('NONCOMPOSITE_GRAVITY', False)
      SM.DesignSteel.SetGroup('COMPOSITE_GRAVITY', False)
      for group in eleGroups:
        SM.DesignSteel.SetGroup(group, True)

      SM.DesignSteel.StartDesign()

      for group in eleGroups:
        SM.FrameObj.SetSelected(group, True, 1)

      # Ensure the virtual load combos are selected [?]
      SM.Results.Setup.DeselectAllCasesAndCombosForOutput()
      for j in range(numberCombos):
        SM.Results.Setup.SetComboSelectedForOutput(combos[j])

      for i, combo in enumerate(config.design_combos):
        SM.DesignSteel.SetComboStrength(combo, False) # reset
        if combo not in combos or (config.size_with_RS and combo in self.ELF_combos) or (not config.size_with_RS and combo in self.RS_combos):
          SM.DesignSteel.SetComboStrength(combo, False)
        else:
          SM.DesignSteel.SetComboStrength(combo, True)

      summaryResults = SM.DesignSteel.GetSummaryResults("", ItemType = 2)


      for j in range(len(self.virtualLoadCases)):
        SM.Results.Setup.SetCaseSelectedForOutput(self.virtualLoadCases[j])
      results = SM.Results.FrameForce("", 3)

      self.envelope_map = collections.defaultdict(list)
      for i in range(summaryResults[0]):
        ratio = summaryResults[2][i]
        member_ID = summaryResults[1][i]
        governing_station = summaryResults[4][i]
        governing_case = summaryResults[5][i]
        self.envelope_map[member_ID] = [ratio, governing_case, governing_station]

      i = 0
      # results are in order of elements and element stations (random element order)

      while i < results[0]:
        member_ID = results[1][i]
        case = results[5][i]
        member = members[member_ID]

        elmSta = 0
        while i + elmSta < len(results[1]) and results[1][i + elmSta] == member_ID and results[5][i + elmSta] == case:
          elmSta +=1

        # assembling virtual work information
        if sizing_iteration > 2 and member_ID in structure.frames:
          load_case.append(case)
          frame_IDs.append(member_ID)
          P_VW.append(results[8][i : i + elmSta])
          T_VW.append(results[11][i : i + elmSta])
          V2_VW.append(results[9][i : i + elmSta])
          M2_VW.append(results[12][i : i + elmSta])
          M3_VW.append(results[13][i : i + elmSta])

        if case == self.envelope_map[member_ID][1]:

          maxP = int(np.abs(max(results[8][i: i + elmSta])) > np.abs(min(results[8][i: i + elmSta]))) * max(results[8][i: i + elmSta]) + int(np.abs(max(results[8][i: i + elmSta])) <= np.abs(min(results[8][i: i + elmSta]))) * min(results[8][i: i + elmSta])
          maxV2 = max(np.abs(results[9][i: i + elmSta])) #take the maximum abs value
          maxV3 = max(np.abs(results[10][i: i + elmSta])) #take the maximum abs value
          maxT = max(np.abs(results[11][i: i + elmSta])) #take the maximum abs value
          maxM2 = max(np.abs(results[12][i: i + elmSta])) #take the maximum abs value
          maxM3 = max(results[13][i: i + elmSta]) # sign matters
          minM3 = min(results[13][i: i + elmSta]) # sign matters
          ratio = self.envelope_map[member_ID][0]
          member.updateGoverningForces(maxP, maxV2, maxV3, maxT, maxM2, minM3, maxM3, ratio, case)

        i += elmSta

      if sizing_iteration > 2:
        # there should be one member_ID-load case array only
        for i in range(len(frame_IDs)):
          member_ID = frame_IDs[i]
          member = members[member_ID]
          case = load_case[i]
          p = P_VW[i]
          t = T_VW[i]
          v2 = V2_VW[i]
          m2 = M2_VW[i]
          m3 = M3_VW[i]
          L = member.L
          info = [member_ID, p, v2 ,m2, m3, t, L]
          self.virtual_forces[case].append(info)