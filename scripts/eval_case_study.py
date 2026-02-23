"""Evaluate costs for a case study structural model and save results.

Runs a full cost evaluation on a pre-sized model, prints a parameter summary,
and writes design summaries, cost breakdowns, and plots to ./parametric/case_study/.
Configure the target model location and design parameters in mdo/config/config.py
before running.
"""
from mdo.analysis.sap import Analysis
from mdo.io.utility import Utility
from mdo.config.config import Config

print('-----CASE STUDY EVAL MODE-----')

config = Config()
utility = Utility()
analysis = Analysis(config)


structure, coster = utility.loadStructure(config, analysis, mode='eval')


parameters = []
parameters.append([config.Yc, config.hr, config.actions, 'normal', config.construction_shoring])
parameters.append([config.size_for_stiffness, config.composite_frames, config.max_continuous_segments])

print('Yc:', config.Yc, '\nhr: ', config.hr, '\nAction: ', config.actions, '\nShoring: ', config.construction_shoring, '\nConcrete: ', 'normal')
print('Stiffness sizing: ', config.size_for_stiffness, '\nComposite frame action: ', config.composite_frames, '\nMax segs: ', config.max_continuous_segments)
print('Size composites: ', config.size_composite, '\nSize non-composites: ', config.size_nonComposite, '\nSize frames: ', config.size_frames, '\nSize connections: ', config.size_connections)



coster.evalCosts(structure, analysis, config)


utility.updateDesignSummary(config, structure, parameters, mode = 'eval')
utility.savePlotsAndTablesLocally(coster, structure, config, mode = 'eval')



