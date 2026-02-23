"""Case study result aggregator and plotter.

Processes gravity system (composite + non-composite beams), lateral system (moment
frames), and connection design results for both the primary parametric run and an
evaluation run. For each dataset it builds:
  - Cost summary and full cost breakdown tables (saved as CSVs)
  - Design schedule tables for sections, studs, cambers, and splices
  - Shear tab and RBS plate/weld/bolt takeoff tables
  - Pie charts breaking down cost by Steel/Concrete x Material/Labor categories

Expected inputs:  pickled plot data in ./parametric/{composite,noncomposite,frames,
                  connections}/ and ./parametric/eval/{...}/
Expected outputs: CSV tables and PNG figures in ./parametric/case_study/
"""
import collections
import pandas as pd
import numpy as np
import pickle
import matplotlib.pyplot as plt

# Reading Composite Data
paths = ['./parametric', './parametric/eval']
best_design = 0

for path in paths:

    suffix = ''
    if 'eval' in path:
        suffix = 'eval_'

    with open(path + '/composite/compositePlotData.pkl', 'rb') as f:
        composite_data = pickle.load(f)
    with open(path + '/noncomposite/noncompositePlotData.pkl', 'rb') as f:
        noncomposite_data = pickle.load(f)
    with open(path + '/frames/framePlotData.pkl', 'rb') as f:
        frame_data = pickle.load(f)
    with open(path + '/connections/connPlotData.pkl', 'rb') as f:
        connection_data = pickle.load(f)

    sec_info = composite_data['sec_info']

    # Extracting composite design information
    compositeDesignInfo = composite_data['composite_design_info']
    compositeCostInfo = composite_data['composite_cost_info']
    composite_sections = compositeDesignInfo['sections']
    composite_actions = compositeDesignInfo['actions']
    composite_cambers = compositeDesignInfo['cambers']
    composite_studs = compositeDesignInfo['studs']
    composite_degs = compositeDesignInfo['degs']
    composite_failures = compositeDesignInfo['failures']

    composite_cost_summary = compositeCostInfo['cost_summary']
    composite_full_cost_data = compositeCostInfo['composite_full_cost_data']
    noncompositeDesignInfo = noncomposite_data['noncomposite_design_info']
    noncompositeCostInfo = noncomposite_data['noncomposite_cost_info']
    noncomposite_sections = noncompositeDesignInfo['sections']
    noncomposite_splices = noncompositeDesignInfo['splices']
    noncomposite_cost_summary = noncompositeCostInfo['cost_summary']
    noncomposite_full_cost_data = noncompositeCostInfo['noncomposite_full_cost_data']


    for key in noncomposite_cost_summary[0]:
        composite_cost_summary[0][key] += noncomposite_cost_summary[0][key]

    for key in noncomposite_full_cost_data[0]:
        composite_full_cost_data[0][key] += noncomposite_full_cost_data[0][key]  



    Ws = [composite_cost_summary[0]['Ws'] + noncomposite_cost_summary[0]['Ws']]
    Wc = [composite_cost_summary[0]['Wc']]

    try:
        # Construct algorithmic failure tables
        composite_failures_table = pd.DataFrame(columns = ['$M_c$', '$D_c$', '$M_u$', '$D_u$', 'Studs', '$a_0 / g$', '$Vu$'])
        for failure in composite_failures:
            composite_failures_table = pd.concat([composite_failures_table, pd.DataFrame([[failure[key] for key in failure.keys()]], columns = composite_failures_table.columns)])
    except (KeyError, ValueError):
        pass


    # Construct cost summary table
    gravity_cost_summary = pd.DataFrame(columns = ['$\bf{W_s}$', '$\bf{W_c}$', '$\bf{W_t}$', '$\bf{Mat_s}$', '$\bf{Lab_s}$', '$\bf{Mat_c}$', '$\bf{Lab_c}$', 
        '${Lab_s/Mat_s}$', '${Lab_c/Mat_c}$', '$\bf{C_t}$'], dtype=np.float64)
    for entry in composite_cost_summary:
        gravity_cost_summary = pd.concat([gravity_cost_summary, pd.DataFrame([ [entry['Ws'], entry['Wc'], entry['Ws'] + entry['Wc'], entry['steel_mat'], entry['steel_lab'], 
        entry['concrete_mat'], entry['concrete_lab'], entry['steel_lab']/entry['steel_mat'], entry['concrete_lab']/entry['concrete_mat'], entry['steel_mat'] + entry['steel_lab'] +
        entry['concrete_mat'] + entry['concrete_lab']]], columns=gravity_cost_summary.columns)])


    # Construct full cost breakdown table
    gravity_full_cost_data = pd.DataFrame(columns = ['Steel Weight', 'Concrete Weight', 'Deck Material', 'Section Material', 'Steel Transportation', 'Stud Material', 'Fireproofing Material', 
        'Reinforcement Material', 'Concrete Material', 'Concrete Transportation', 'W Section Labor', 'Camber Labor', 'Stud Labor', 'Coping Labor', 'Reinforcement Labor',
        'Formwork Labor', 'Vibration Labor', 'Pouring Labor', 'Curing Labor', 'Splice Labor', 'Composite Material Cost', 'Composite Labor Cost', 'Total Composite Cost'])

    for i, entry in enumerate(composite_full_cost_data):
        data = [[Ws[i], Wc[i]] + [entry[key] for key in entry] + [composite_cost_summary[i]['steel_mat'] + composite_cost_summary[i]['concrete_mat'], composite_cost_summary[i]['steel_lab'] + composite_cost_summary[i]['concrete_lab'], +
        composite_cost_summary[i]['steel_mat'] + composite_cost_summary[i]['concrete_mat'] + composite_cost_summary[i]['steel_lab'] + composite_cost_summary[i]['concrete_lab']]]
        gravity_full_cost_data = pd.concat([gravity_full_cost_data, pd.DataFrame(data, columns=gravity_full_cost_data.columns)])


    labels = ['Steel Material', 'Concrete Material', 'Steel Labor', 'Concrete Labor']
    sizes = [gravity_cost_summary.iloc[0][3], gravity_cost_summary.iloc[0][5], gravity_cost_summary.iloc[0][4], gravity_cost_summary.iloc[0][6]]
    fig, ax = plt.subplots()

    wedges, texts, autotexts = ax.pie(sizes, autopct='%1.1f%%', shadow=False, textprops={'size': 'larger', 'color':'black'}, 
        startangle=0, labeldistance = 0.5, wedgeprops = {'linewidth': 3})


    bbox_props = dict(boxstyle="square,pad=0.3", fc="w", ec="k", lw=0.72)
    kw = dict(arrowprops=dict(arrowstyle="-"),
              bbox=bbox_props, zorder=0, va="center")

    for i, p in enumerate(wedges):
        ang = (p.theta2 - p.theta1)/2. + p.theta1
        y = np.sin(np.deg2rad(ang))
        x = np.cos(np.deg2rad(ang))
        horizontalalignment = {-1: "right", 1: "left"}[int(np.sign(x))]
        connectionstyle = "angle,angleA=0,angleB={}".format(ang)
        kw["arrowprops"].update({"connectionstyle": connectionstyle})
        ax.annotate(labels[i], xy=(x, y), xytext=(1.1*np.sign(x), 1.1*y),
                    horizontalalignment=horizontalalignment, **kw)

    ax.axis('equal')

    # GRAVITY DATA
    design_summary = pd.DataFrame({'Design Component': ['Beam Sections'] * len(composite_sections[0].keys()) + ['Column Sections'] * len(noncomposite_sections[0].keys()),
        'Label': list(composite_sections[0].keys()) + list(noncomposite_sections[0].keys()),
        'Count': [composite_sections[0][key] for key in composite_sections[0]] + [noncomposite_sections[0][key] for key in noncomposite_sections[0]]}).sort_values(['Design Component', 'Count'], 0, False)

    
    design_summary = pd.concat([design_summary, pd.DataFrame({'Design Component': ['Studs'] * len(composite_studs[0].keys()) + ['Splices'], 
        'Label': list(composite_studs[0].keys()) + ['CJP Column Welds'],
        'Count': [composite_studs[0][key] for key in composite_studs[0]] + [noncomposite_splices[0]]}).sort_values(['Count'], 0, False)])

    design_summary = pd.concat([design_summary, pd.DataFrame({'Design Component': ['Cambers'] * len(composite_cambers[0].keys()), 
        'Label': list(composite_cambers[0].keys()),
        'Count': [composite_cambers[0][key] for key in composite_cambers[0]]}).sort_values('Count', 0, False) ])


    (gravity_cost_summary).T.to_csv(path_or_buf ='./parametric/case_study/{}gravity_cost_summary.csv'.format(suffix))
    (gravity_full_cost_data).T.to_csv(path_or_buf = './parametric/case_study/{}gravity_full_cost_data.csv'.format(suffix))

    design_summary.to_csv(path_or_buf = './parametric/case_study/{}gravity_design_summary.csv'.format(suffix), index=False)

    plt.savefig('./parametric/case_study/{}gravity_pie_chart.png'.format(suffix), dpi=None, facecolor='w', edgecolor='w',
        orientation='portrait', papertype=None, format=None,
        transparent=False, bbox_inches=None, pad_inches=0.1,
        frameon=None, metadata=None)

    try:
        (composite_failures_table).T.to_csv(path_or_buf = './parametric/case_study/{}composite_failures_table.csv'.format(suffix))
    except (KeyError, ValueError):
        pass


    frameDesignInfo = frame_data['frame_design_info']
    frameCostInfo = frame_data['frame_cost_info']
    frame_algo = frameDesignInfo['algo']
    frame_sections = frameDesignInfo['sections']
    frame_studs = frameDesignInfo['studs']
    frame_splices = frameDesignInfo['splices']
    frame_cost_summary = frameCostInfo['cost_summary']
    frame_full_cost_data = frameCostInfo['frame_full_cost_data']

    Ws = [frame_cost_summary[0]['Ws']]
    Wc = [frame_cost_summary[0]['Wc']]


    lateral_cost_summary = pd.DataFrame(columns = ['$\bf{W_s}$','$\bf{W_c}$','$\bf{W_t}$', '$\bf{Mat_s}$', '$\bf{Lab_s}$', '$\bf{Mat_c}$', '$\bf{Lab_c}$', 
        '${Lab_s/Mat_s}$', '${Lab_c/Mat_c}$', '$\bf{C_t}$'], dtype=np.float64)
    for entry in frame_cost_summary:
        lateral_cost_summary = pd.concat([lateral_cost_summary, pd.DataFrame([ [entry['Ws'], entry['Wc'], entry['Ws'] + entry['Wc'], entry['steel_mat'], entry['steel_lab'], 
        entry['concrete_mat'], entry['concrete_lab'], entry['steel_lab']/entry['steel_mat'], entry['concrete_lab']/entry['concrete_mat'], entry['steel_mat'] + entry['steel_lab'] +
        entry['concrete_mat'] + entry['concrete_lab']]], columns=lateral_cost_summary.columns)])

    lateral_full_cost_data = pd.DataFrame(columns = ['Steel Weight', 'Concrete Weight', 'Deck Material', 'Section Material', 'Steel Transportation', 'Stud Material', 'Fireproofing Material', 
        'Reinforcement Material', 'Concrete Material', 'Concrete Transportation', 'W Section Labor', 'Camber Labor', 'Stud Labor', 'Coping Labor', 'Reinforcement Labor',
        'Formwork Labor', 'Vibration Labor', 'Pouring Labor', 'Curing Labor', 'Splice Labor', 'Frame Material Cost', 'Frame Labor Cost', 'Total Frame Cost'])


    for i, entry in enumerate(frame_full_cost_data):
        data = [ [Ws[i], Wc[i]] + [entry[key] for key in entry] + [frame_cost_summary[i]['steel_mat'] + frame_cost_summary[i]['concrete_mat'], frame_cost_summary[i]['steel_lab'] + frame_cost_summary[i]['concrete_lab'],
        frame_cost_summary[i]['steel_mat'] + frame_cost_summary[i]['concrete_mat'] + frame_cost_summary[i]['steel_lab'] + frame_cost_summary[i]['concrete_lab']] ]
        lateral_full_cost_data = pd.concat([lateral_full_cost_data, pd.DataFrame(data, columns=lateral_full_cost_data.columns)])



    labels = ['Steel Material', 'Concrete Material', 'Steel Labor', 'Concrete Labor']
    sizes = [lateral_cost_summary.iloc[0][3], lateral_cost_summary.iloc[0][5], lateral_cost_summary.iloc[0][4], lateral_cost_summary.iloc[0][6]]
    fig, ax = plt.subplots()

    wedges, texts, autotexts = ax.pie(sizes, autopct='%1.1f%%', shadow=False, textprops={'size': 'larger', 'color':'black'}, 
        startangle=0, labeldistance = 0.5, wedgeprops = {'linewidth': 3})


    bbox_props = dict(boxstyle="square,pad=0.3", fc="w", ec="k", lw=0.72)
    kw = dict(arrowprops=dict(arrowstyle="-"),
              bbox=bbox_props, zorder=0, va="center")

    for i, p in enumerate(wedges):
        ang = (p.theta2 - p.theta1)/2. + p.theta1
        y = np.sin(np.deg2rad(ang))
        x = np.cos(np.deg2rad(ang))
        horizontalalignment = {-1: "right", 1: "left"}[int(np.sign(x))]
        connectionstyle = "angle,angleA=0,angleB={}".format(ang)
        kw["arrowprops"].update({"connectionstyle": connectionstyle})
        ax.annotate(labels[i], xy=(x, y), xytext=(1.1*np.sign(x), 1.1*y),
                    horizontalalignment=horizontalalignment, **kw)

    ax.axis('equal')


    # Construct best design information table
    design_summary = pd.DataFrame({'Design Component': ['Sections'] * len(frame_sections[0].keys()),
        'Label': list(frame_sections[0].keys()),
        'Count': [frame_sections[0][key] for key in frame_sections[0]]}).sort_values('Count',0,False)

    design_summary = pd.concat([design_summary, pd.DataFrame({'Design Component': ['Studs'] * len(frame_studs[0].keys()) + ['Splices'], 
        'Label': list(frame_studs[0].keys()) + ['CJP Column Welds'],
        'Count': [frame_studs[0][key] for key in frame_studs[0]] + [frame_splices[0]]})])

    # Saving Table Data

    plt.savefig('./parametric/case_study/{}lateral_pie_chart.png'.format(suffix), dpi=None, facecolor='w', edgecolor='w',
        orientation='portrait', papertype=None, format=None,
        transparent=False, bbox_inches=None, pad_inches=0.1,
        frameon=None, metadata=None)



    (lateral_cost_summary).T.to_csv(path_or_buf = './parametric/case_study/{}lateral_cost_summary.csv'.format(suffix))
    design_summary.to_csv(path_or_buf = './parametric/case_study/{}lateral_design_summary.csv'.format(suffix), index=False)
    (lateral_full_cost_data).T.to_csv(path_or_buf = './parametric/case_study/{}lateral_full_cost_data.csv'.format(suffix))


    connDesignInfo = connection_data['conn_design_info']
    connCostInfo = connection_data['conn_cost_info']
    cost_summary = connCostInfo['cost_summary']
    full_cost_data = connCostInfo['connection_full_cost_data']
    failures = connDesignInfo['failures']
    shear_tab_schedule = connDesignInfo['shear_tab_schedule'][0]
    unique_shear_tabs_b = connDesignInfo['unique_shear_tabs_b'][0]
    unique_shear_tabs_p = connDesignInfo['unique_shear_tabs_p'][0]
    shear_tab_plates = connDesignInfo['shear_tab_plates'][0]
    shear_tab_welds = connDesignInfo['shear_tab_welds'][0]
    shear_tab_bolts = connDesignInfo['shear_tab_bolts'][0]


    RBS_schedule = connDesignInfo['RBS_schedule'][0]
    RBS_plates = connDesignInfo['RBS_plates'][0]
    RBS_bolts = connDesignInfo['RBS_bolts'][0]
    RBS_welds = connDesignInfo['RBS_welds'][0]
    RBS_cpdp = connDesignInfo['RBS_cpdp'][0]


    average_RBS_schedule = pd.DataFrame(columns = ['Section', 'Count', '$a \ [\times b_f]$', '$a \ [in]$', '$b \ [\times d]$', '$b\ [in]$', '$c\ [\times b_f]$', '$c\ [in]$', '$R \ [in]$'])
    sec_counts = collections.defaultdict(int)
    for sec in RBS_schedule:
        sec_counts[sec] += len(RBS_schedule[sec])

    for sec in RBS_schedule:
        cut_info = np.array(RBS_schedule[sec])
        bf = sec_info['W'][sec]['bf']
        d = sec_info['W'][sec]['d']
        # a, b, c are RBS cut parameters as fractions of bf and d (AISC 358 §5.8)
        a = np.average(cut_info[:,0])  # distance from column face to start of cut [x bf]
        b = np.average(cut_info[:,1])  # length of reduced region [x d]
        c = np.average(cut_info[:,2])  # depth of cut [x bf]
        a_bf = np.round(a*bf, 2)
        b_d = np.round(b*d, 2)
        c_bf = np.round(c*bf, 2)
        # Circular arc radius from chord half-length b_d and sagitta c_bf: R = (4c^2 + b^2)/(8c)
        R = np.round((4*c_bf**2 + b_d**2)/(8*c_bf), 2)
        average_RBS_schedule = pd.concat([average_RBS_schedule, pd.DataFrame([[sec, sec_counts[sec], a, a_bf, b, b_d, c, c_bf, R]], columns = average_RBS_schedule.columns)]).sort_values('Count', 0, False)

    RBS_plate_takeoff = pd.DataFrame(columns = ['Type', '$H_p \ [in]$', '$L_p \ [in]$', '$t_p \ [in]$', 'Count'])
    for plate in RBS_plates:
        typ, h, l, t = plate
        count = RBS_plates[plate]
        RBS_plate_takeoff = pd.concat([RBS_plate_takeoff, pd.DataFrame([[typ, h, l, t, count]], columns = RBS_plate_takeoff.columns)]).sort_values(['Type', 'Count'], 0, False)


    RBS_weld_takeoff = pd.DataFrame(columns = ['Location', 'Type', 'Size $[in]$', 'Length $[in]$'])
    for weld in RBS_welds:
        loc, typ, w = weld
        L = RBS_welds[weld]
        RBS_weld_takeoff = pd.concat([RBS_weld_takeoff, pd.DataFrame([[loc, typ, w, L]], columns = RBS_weld_takeoff.columns)]).sort_values(['Location', 'Length $[in]$'], 0, False)

    RBS_bolt_takeoff = pd.DataFrame(columns = ['Bolts', 'Count'])
    for nb in RBS_bolts:
        count = RBS_bolts[nb]
        RBS_bolt_takeoff = pd.concat([RBS_bolt_takeoff, pd.DataFrame([[nb, count]], columns = RBS_bolt_takeoff.columns)]).sort_values('Count', 0, False)

    try:
        algo_failures = pd.DataFrame({'Failure': list(failures.keys()), 'Count': [failures[key] for key in failures]}).sort_values('Count', 0, False)
    except (KeyError, ValueError):
        pass

    average_shear_tab_schedule = pd.DataFrame(columns = ['Section', 'Count', 'Mean $n_b$', 'Mean $w$', 'Mean $t$', 'Mean ratio', 'Max $n_b$', 'Max $w$', 'Max $t$', 'Max ratio'])
    sec_counts = collections.defaultdict(int)

    for sec in shear_tab_schedule:
        sec_counts[sec] += len(shear_tab_schedule[sec])
    for sec in shear_tab_schedule:
        a = np.array(shear_tab_schedule[sec])
        b = np.average(a[:,0])        # mean number of bolt rows
        t = np.average(a[:,1])        # mean plate thickness [in]
        w = np.average(a[:,2])        # mean plate height [in]
        d_ratio = np.average(a[:,3])  # mean demand/capacity ratio
        b_max = np.max(a[:,0])
        t_max = np.max(a[:,1])
        w_max = np.max(a[:,2])
        d_ratio_max = np.max(a[:,3])
        average_shear_tab_schedule = pd.concat([average_shear_tab_schedule, pd.DataFrame([[sec, sec_counts[sec], b, w, t, d_ratio, b_max, w_max, t_max, d_ratio_max]], columns = average_shear_tab_schedule.columns)])



    shear_plate_takeoff = pd.DataFrame(columns = ['Location', '$H_p \ [in]$', '$L_p \ [in]$', '$t_p \ [in]$', 'Count'])
    for plate in shear_tab_plates:
        typ, h, l, t = plate
        count = shear_tab_plates[plate]
        shear_plate_takeoff = pd.concat([shear_plate_takeoff, pd.DataFrame([[typ, h, l, t, count]], columns = shear_plate_takeoff.columns)]).sort_values(['Location', 'Count'], 0, False)


    shear_weld_takeoff = pd.DataFrame(columns = ['Location', 'Size $[in]$', 'Length $[in]$'])
    for weld in shear_tab_welds:
        typ, w = weld
        L = shear_tab_welds[weld]
        shear_weld_takeoff = pd.concat([shear_weld_takeoff, pd.DataFrame([[typ, w, L]], columns = shear_weld_takeoff.columns)]).sort_values(['Location', 'Length $[in]$'], 0, False)

    shear_bolt_takeoff = pd.DataFrame(columns = ['Rows', 'Columns', 'Bolts', 'Count'])
    for bolts in shear_tab_bolts:
        ny, nx, nb = bolts
        count = shear_tab_bolts[bolts]
        shear_bolt_takeoff = pd.concat([shear_bolt_takeoff, pd.DataFrame([[ny, nx, nb, count]], columns = shear_bolt_takeoff.columns)]).sort_values('Count', 0, False)




    connection_full_cost_data = pd.DataFrame(columns = ['Bolt Material', 'Weld Material', 'Plate Material', 'Bolt Labor', 'Weld Labor', 'Plate Labor', 'RBS Cut Labor'])
    for i, entry in enumerate(full_cost_data):
        data = [entry[key] for key in entry]
        connection_full_cost_data = pd.concat([connection_full_cost_data, pd.DataFrame([data], columns=connection_full_cost_data.columns)])

    labels = ['Bolt Material', 'Weld Material', 'Plate Material', 'Bolt Labor', 'Weld Labor', 'Plate Labor', 'RBS Cut Labor',]
    sizes = [full_cost_data[0]['bolt_material'], full_cost_data[0]['weld_material'], full_cost_data[0]['plate_material'], full_cost_data[0]['bolt_labor'], full_cost_data[0]['weld_labor'], full_cost_data[0]['plate_labor'],full_cost_data[0]['cut_labor'],]
    fig, ax = plt.subplots()

    explode = (0, 0, 0, 0, 0, 0, 0)
    wedges, texts, autotexts = ax.pie(sizes, radius = 1, pctdistance = 0.7, explode = explode, autopct='%1.1f%%', shadow=False, textprops={'size': 'larger', 'color':'black'}, 
        startangle=0, labeldistance = 0.5, wedgeprops = {'linewidth': 3})


    bbox_props = dict(boxstyle="square,pad=0.3", fc="w", ec="k", lw=0.72)
    kw = dict(arrowprops=dict(arrowstyle="-"),
              bbox=bbox_props, zorder=0, va="center")

    for i, p in enumerate(wedges):
        ang = (p.theta2 - p.theta1)/2. + p.theta1
        y = np.sin(np.deg2rad(ang))
        x = np.cos(np.deg2rad(ang))
        horizontalalignment = {-1: "right", 1: "left"}[int(np.sign(x))]
        connectionstyle = "angle,angleA=0,angleB={}".format(ang)
        kw["arrowprops"].update({"connectionstyle": connectionstyle})
        ax.annotate(labels[i], xy=(x, y), xytext=(1.1*np.sign(x), 1.1*y),
                    horizontalalignment=horizontalalignment, **kw)

    ax.axis('equal')

    plt.savefig('./parametric/case_study/{}connection_pie_chart.png'.format(suffix), dpi=None, facecolor='w', edgecolor='w',
        orientation='portrait', papertype=None, format=None,
        transparent=False, bbox_inches=None, pad_inches=0.1,
        frameon=None, metadata=None)


    (average_shear_tab_schedule).T.to_csv(path_or_buf = './parametric/case_study/{}average_shear_tab_schedule_T.csv'.format(suffix))
    shear_bolt_takeoff.to_csv(path_or_buf = './parametric/case_study/{}shear_bolt_takeoff.csv'.format(suffix))
    shear_weld_takeoff.to_csv(path_or_buf = './parametric/case_study/{}shear_weld_takeoff.csv'.format(suffix))
    shear_plate_takeoff.to_csv(path_or_buf = './parametric/case_study/{}shear_plate_takeoff.csv'.format(suffix))

    try:
        algo_failures.to_csv(path_or_buf = './parametric/case_study/{}algo_failures.csv'.format(suffix))
    except (KeyError, ValueError):
        pass


    average_RBS_schedule.to_csv(path_or_buf = './parametric/case_study/{}average_RBS_schedule.csv'.format(suffix))
    RBS_bolt_takeoff.to_csv(path_or_buf = './parametric/case_study/{}RBS_bolt_takeoff.csv'.format(suffix))
    RBS_weld_takeoff.to_csv(path_or_buf = './parametric/case_study/{}RBS_weld_takeoff.csv'.format(suffix))
    RBS_plate_takeoff.to_csv(path_or_buf = './parametric/case_study/{}RBS_plate_takeoff.csv'.format(suffix))


    (connection_full_cost_data).T.to_csv(path_or_buf = './parametric/case_study/{}connection_full_cost_data_T.csv'.format(suffix))

    
    labels = ['Steel Material', 'Concrete Material', 'Steel Labor', 'Concrete Labor']
    steel_mat = gravity_cost_summary.iloc[0][3] + lateral_cost_summary.iloc[0][3] + full_cost_data[0]['bolt_material'] + full_cost_data[0]['weld_material'] + full_cost_data[0]['plate_material']
    concrete_mat = gravity_cost_summary.iloc[0][5] + lateral_cost_summary.iloc[0][5]
    steel_lab = gravity_cost_summary.iloc[0][4] + lateral_cost_summary.iloc[0][4] + full_cost_data[0]['bolt_labor'] + full_cost_data[0]['weld_labor'] + full_cost_data[0]['plate_labor'] + full_cost_data[0]['cut_labor']
    concrete_lab =  gravity_cost_summary.iloc[0][6] + lateral_cost_summary.iloc[0][6]
    sizes = [steel_mat, concrete_mat, steel_lab, concrete_lab,]

    fig, ax = plt.subplots()

    wedges, texts, autotexts = ax.pie(sizes, radius = 1, pctdistance = 0.7, autopct='%1.1f%%', shadow=False, textprops={'size': 'larger', 'color':'black'}, 
        startangle=0, labeldistance = 0.5, wedgeprops = {'linewidth': 3})


    bbox_props = dict(boxstyle="square,pad=0.3", fc="w", ec="k", lw=0.72)
    kw = dict(arrowprops=dict(arrowstyle="-"),
              bbox=bbox_props, zorder=0, va="center")

    for i, p in enumerate(wedges):
        ang = (p.theta2 - p.theta1)/2. + p.theta1
        y = np.sin(np.deg2rad(ang))
        x = np.cos(np.deg2rad(ang))
        horizontalalignment = {-1: "right", 1: "left"}[int(np.sign(x))]
        connectionstyle = "angle,angleA=0,angleB={}".format(ang)
        kw["arrowprops"].update({"connectionstyle": connectionstyle})
        ax.annotate(labels[i], xy=(x, y), xytext=(1.1*np.sign(x), 1.1*y),
                    horizontalalignment=horizontalalignment, **kw)

    ax.axis('equal')

    plt.savefig('./parametric/case_study/{}total_pie_chart.png'.format(suffix), dpi=None, facecolor='w', edgecolor='w',
        orientation='portrait', papertype=None, format=None,
        transparent=False, bbox_inches=None, pad_inches=0.1,
        frameon=None, metadata=None)


    total_full_cost_data = gravity_full_cost_data.add(lateral_full_cost_data)
    (total_full_cost_data).T.to_csv(path_or_buf = './parametric/case_study/{}total_full_cost_data.csv'.format(suffix))





