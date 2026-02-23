"""Connection design parametric study plotter.

Loads pickled connection optimization results (shear tab and RBS moment connection
schedules, plate/weld/bolt takeoffs), builds summary tables, saves CSVs, and
generates a pie chart breaking down connection cost by material and labor category.

Expected input:  ./parametric/eval/connections/connPlotData.pkl
Expected outputs: CSV tables and PNG figures in ./parametric/eval/connections/
"""
import collections
import pandas as pd
import numpy as np
import pickle
import matplotlib.pyplot as plt

# Reading frame Data
path = './parametric/eval/connections/'
best_design = 0 #10-C, 26-NC
with open(path + 'connPlotData.pkl', 'rb') as f:
    data = pickle.load(f)
sec_info = data['sec_info']

# Extracting frame design information
connDesignInfo = data['conn_design_info']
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
    shear_plate_takeoff = pd.concat([shear_plate_takeoff, pd.DataFrame([[typ, h, l, t, count]], columns = shear_plate_takeoff.columns)]).sort_values('Count', 0, False)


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


connCostInfo = data['conn_cost_info']
cost_summary = connCostInfo['cost_summary']
full_cost_data = connCostInfo['connection_full_cost_data']

connection_full_cost_data = pd.DataFrame(columns = ['Bolt Material', 'Weld Material', 'Plate Material', 'Bolt Labor', 'Weld Labor', 'Plate Labor', 'RBS Cut Labor'])
for i, entry in enumerate(full_cost_data):
    data = [entry[key] for key in entry]
    connection_full_cost_data = pd.concat([connection_full_cost_data, pd.DataFrame([data], columns=connection_full_cost_data.columns)])

labels = ['Bolt Material', 'Weld Material', 'Plate Material', 'Bolt Labor', 'Weld Labor', 'Plate Labor', 'RBS Cut Labor',]
sizes = [full_cost_data[0]['bolt_material'], full_cost_data[0]['weld_material'], full_cost_data[0]['plate_material'], full_cost_data[0]['bolt_labor'], full_cost_data[0]['weld_labor'], full_cost_data[0]['plate_labor'],full_cost_data[0]['cut_labor'],]
fig, ax = plt.subplots()

explode = (0.05, 0.1, 0.15, 0.25, 0, 0, 0)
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
    ax.annotate(labels[i], xy=(x, y), xytext=(1.1*np.sign(x), 1.5*y),
                horizontalalignment=horizontalalignment, **kw)

ax.axis('equal')

plt.savefig(path + 'connection_pie_chart.png', dpi=None, facecolor='w', edgecolor='w',
    orientation='portrait', papertype=None, format=None,
    transparent=False, bbox_inches=None, pad_inches=0.1,
    frameon=None, metadata=None)


# Saving Table Data

(average_shear_tab_schedule).T.to_csv(path_or_buf = path + 'average_shear_tab_schedule_T.csv')
shear_bolt_takeoff.to_csv(path_or_buf = path + 'shear_bolt_takeoff.csv')
shear_weld_takeoff.to_csv(path_or_buf = path + 'shear_weld_takeoff.csv')
shear_plate_takeoff.to_csv(path_or_buf = path + 'shear_plate_takeoff.csv')

try:
    algo_failures.to_csv(path_or_buf = path + 'algo_failures.csv')
except (KeyError, ValueError):
    pass


average_RBS_schedule.to_csv(path_or_buf = path + 'average_RBS_schedule.csv')
RBS_bolt_takeoff.to_csv(path_or_buf = path + 'RBS_bolt_takeoff.csv')
RBS_weld_takeoff.to_csv(path_or_buf = path + 'RBS_weld_takeoff.csv')
RBS_plate_takeoff.to_csv(path_or_buf = path + 'RBS_plate_takeoff.csv')


connection_full_cost_data.index = range(1, len(connection_full_cost_data.index ) + 1)
(connection_full_cost_data).T.to_csv(path_or_buf = path + 'full_cost_data_T.csv')


