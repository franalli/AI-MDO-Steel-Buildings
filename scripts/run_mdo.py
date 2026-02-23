"""Main MDO entry point: gravity sizing, full analysis, and optional topology optimization.

Workflow:
  1. Load configuration, utility, analysis engine, and structure from the model file.
  2. Size gravity system: composite beams (if enabled), then non-composite members.
  3. Run full structural analysis across all load combinations.
  4. Iterate: size moment frames, re-analyze, and check topology convergence until
     the topology flag converges or topology optimization is disabled.
  5. Report final section sizes and total runtime.

Run from the project root after configuring mdo/config/config.py.
"""
import numpy as np
from mdo.analysis.sap import Analysis
from mdo.io.utility import Utility
import time
from mdo.config.config import Config

time0 = time.time()
config = Config()
utility = Utility()
analysis = Analysis(config)
structure, coster = utility.loadStructure(config, analysis)

if config.checkpoint is None:
    # size gravity system (the composite beams and the columns)
    if config.size_composite and len(structure.composites) != 0:
        analysis.run(utility, config, structure, ['COMPOSITE_GRAVITY'], ['1.4DEAD', '1.2DEAD+1.6LIVE']) # run only vertical combos on only noncomposite elements
        structure.size(utility, analysis, coster, 'COMPOSITE_GRAVITY')
        coster.determineCompositeCosts(structure, config)
    if config.size_nonComposite and len(structure.noncomposites) != 0:
        analysis.run(utility, config, structure, ['NONCOMPOSITE_GRAVITY'], ['1.4DEAD', '1.2DEAD+1.6LIVE']) # run only vertical combos on only noncomposite elements
        structure.size(utility, analysis, coster, 'NONCOMPOSITE_GRAVITY')
        coster.determineNonCompositeCosts(structure, config, structure.noncomposites)

analysis.run(utility, config, structure, autoComboGen = config.autoLoadGen)


while not utility.topology_converged:
    utility.resetSizingLoopInfo()
    if config.size_frames and len(structure.frames) != 0:
        while not utility.sizing_converged:
            structure.size(utility, analysis, coster, 'FRAMES')
            utility.sizing_iteration += 1 #run all load combinations
            analysis.run(utility, config, structure, ['FRAMES']) # run all combos on frame elements only
            print('\tVOLUME:', structure.determineVolume())
            if utility.sizing_iteration > config.max_sizing_iterations:
                utility.sizing_feasible = False
                break
        coster.determineNonCompositeCosts(structure, config, structure.frames)
    else:
        structure.processLateralSystemContinuity(utility, moment_frame = config.moment_frame)
    if not config.topology:
        utility.saveCheckpoint(structure, coster, analysis, config, label = 'frames', cost_info = True)
        break
    structure.optimize(utility, analysis)

if config.renameConverged:
    utility.displaySizeInfo(analysis, structure)

print('Total Runtime: {} min'.format(np.round((time.time() - time0)/60.0)))

analysis.SM.SetModelIsLocked(False)
analysis.SM.File.Save()

