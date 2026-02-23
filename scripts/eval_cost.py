"""Evaluate and report the total cost of a pre-sized structural model.

Usage:
    python scripts/eval_cost.py [path_to_model_folder]

If no path argument is given, the model in ./SAPMODEL/ is evaluated.

Instructions:
  - Copy the model file (.sdb or .EDB) to the target folder before running.
  - Clear __pycache__ and stale model output files when re-running on a fresh model.
"""
from mdo.analysis.sap import Analysis
from mdo.io.utility import Utility
import sys
from mdo.config.config import Config
if __name__=="__main__":
    config = Config()
    utility = Utility()
    config.checkpoint = None
    if len(sys.argv) > 1:
        # evalute structure in folder passed as argument
        config.origin_path = sys.argv[1]
    else:
        # evaluate structure in the ./SAPMODEL/ folder
        config.origin_path = config.destination_path

    print('-----Evaluating cost of structure at {}----\n'.format(config.origin_path))
    analysis = Analysis(config)
    structure = utility.loadStructure(config, analysis, mode = 'eval')
    analysis.run(utility, config, structure)
    structure.processLateralSystemContinuity(utility, moment_frame = config.moment_frame)
    structure.cost(analysis, mode = 'eval')


