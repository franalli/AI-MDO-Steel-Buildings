"""Lateral moment frame parametric study plotter.

Loads pickled frame optimization results, builds cost and design summary tables,
saves CSVs, and generates plots: algorithm convergence (drift violations and steel
volume by iteration), weight-vs-cost scatter plots, and the quadratic erection cost
model curve used to estimate field erection labor.

Expected input:  ./parametric/frames/framePlotData.pkl
Expected outputs: CSV tables and PNG figures in ./parametric/frames/
"""
import pandas as pd
import numpy as np
import pickle
import matplotlib.pyplot as plt

# Reading frame Data
path = './parametric/frames/'
best_design = 26 #10-C, 26-NC
with open(path + 'framePlotData.pkl', 'rb') as f:
    data = pickle.load(f)
sec_info = data['sec_info']

# Extracting frame design information
frameDesignInfo = data['frame_design_info']
params = frameDesignInfo['params'][0]
algo = frameDesignInfo['algo']
sections = frameDesignInfo['sections']
studs = frameDesignInfo['studs']
splices = frameDesignInfo['splices']


frameCostInfo = data['frame_cost_info']
cost_summary = frameCostInfo['cost_summary']
full_cost_data = frameCostInfo['frame_full_cost_data']

Ws = np.array([entry['Ws'] for entry in cost_summary]) # Weight of steel
Wc = np.array([entry['Wc'] for entry in cost_summary]) # Weight of concrete
Wt = Ws + Wc # Total weight

Cs = np.array([entry['steel_mat'] + entry['steel_lab'] for entry in cost_summary])
Cc = np.array([entry['concrete_mat'] + entry['concrete_lab'] for entry in cost_summary])
Ct = Cs + Cc

frame_cost_summary = pd.DataFrame(columns = ['$\bf{W_s}$','$\bf{W_c}$','$\bf{W_t}$', '$\bf{Mat_s}$', '$\bf{Lab_s}$', '$\bf{Mat_c}$', '$\bf{Lab_c}$', 
    '${Lab_s/Mat_s}$', '${Lab_c/Mat_c}$', '$\bf{C_t}$'], dtype=np.float64)
for entry in cost_summary:
    frame_cost_summary = pd.concat([frame_cost_summary, pd.DataFrame([ [entry['Ws'], entry['Wc'], entry['Ws'] + entry['Wc'], entry['steel_mat'], entry['steel_lab'], 
    entry['concrete_mat'], entry['concrete_lab'], entry['steel_lab']/entry['steel_mat'], entry['concrete_lab']/entry['concrete_mat'], entry['steel_mat'] + entry['steel_lab'] +
    entry['concrete_mat'] + entry['concrete_lab']]], columns=frame_cost_summary.columns)])


frame_full_cost_data = pd.DataFrame(columns = ['Steel Weight', 'Concrete Weight', 'Deck Material', 'Section Material', 'Steel Transportation', 'Stud Material', 'Fireproofing Material', 
    'Reinforcement Material', 'Concrete Material', 'Concrete Transportation', 'W Section Labor', 'Camber Labor', 'Stud Labor', 'Reinforcement Labor',
    'Formwork Labor', 'Vibration Labor', 'Pouring Labor', 'Curing Labor', 'Splice Labor', 'Frame Material Cost', 'Frame Labor Cost', 'Total Frame Cost'])
for i, entry in enumerate(full_cost_data):
    data = [[Ws[i], Wc[i]] + [entry[key] for key in entry] + [cost_summary[i]['steel_mat'] + cost_summary[i]['concrete_mat'], cost_summary[i]['steel_lab'] + cost_summary[i]['concrete_lab'], +
    cost_summary[i]['steel_mat'] + cost_summary[i]['concrete_mat'] + cost_summary[i]['steel_lab'] + cost_summary[i]['concrete_lab']]]
    frame_full_cost_data = pd.concat([frame_full_cost_data, pd.DataFrame(data, columns=frame_full_cost_data.columns)])


# Construct best design pie chart
labels = ['Steel Material', 'Concrete Material', 'Steel Labor', 'Concrete Labor']
sizes = [frame_cost_summary.iloc[best_design][3], frame_cost_summary.iloc[best_design][5], frame_cost_summary.iloc[best_design][4], frame_cost_summary.iloc[best_design][6]]
fig, ax = plt.subplots()

wedges, texts, autotexts = ax.pie(sizes, autopct='%1.1f%%', shadow=False, textprops={'size': 'larger', 'color':'white'}, 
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

plt.savefig(path + 'pie_chart_summary_{}.png'.format(best_design), dpi=None, facecolor='w', edgecolor='w',
    orientation='portrait', papertype=None, format=None,
    transparent=False, bbox_inches=None, pad_inches=0.1,
    frameon=None, metadata=None)

# Construct best design information table
best_design_summary = pd.DataFrame({'Design Component': ['Sections'] * len(sections[best_design].keys()),
    'Label': list(sections[best_design].keys()),
    'Count': [sections[best_design][key] for key in sections[best_design]]}).sort_values('Count',0,False)

best_design_summary = pd.concat([best_design_summary, pd.DataFrame({'Design Component': ['Studs'] * len(studs[best_design].keys()) + ['Splices'], 
    'Label': list(studs[best_design].keys()) + ['CJP Column Welds'],
    'Count': [studs[best_design][key] for key in studs[best_design]] + [splices[best_design]]})])

parameters_table = pd.DataFrame(columns = ['Stiffness', 'Composite Action', 'Max segs', 'Seismic Mass'])
for entry in params:
    St = 'no'
    if entry[0]:
        St = 'yes'
    A = 'no'
    if entry[1]:
        A = 'yes'

    entry_str = [St, A, str(entry[2]), str(entry[3])]
    parameters_table = pd.concat([parameters_table, pd.DataFrame([entry_str], columns = parameters_table.columns)])



# Saving Table Data
parameters_table.index = range(1, len(parameters_table.index ) + 1)
frame_cost_summary.index = range(1, len(frame_cost_summary.index ) + 1)
frame_full_cost_data.index = range(1, len(frame_full_cost_data.index ) + 1)
parameters_table.to_csv(path_or_buf = path + '/parameters.csv')
frame_cost_summary.to_csv(path_or_buf = path + '/cost_summary.csv')
(frame_cost_summary).T.to_csv(path_or_buf = path + '/cost_summary_T.csv')
best_design_summary.to_csv(path_or_buf = path + '/best_design_summary.csv', index=False)
frame_full_cost_data.to_csv(path_or_buf = path + 'full_cost_data.csv')
(frame_full_cost_data).T.to_csv(path_or_buf = path + 'full_cost_data_T.csv')
# PLOTTING
plt.rcParams["font.family"] = "Times New Roman"
plt.rcParams['font.serif'] = 'Ubuntu'
plt.rcParams['font.monospace'] = 'Ubuntu Mono'
plt.rcParams['font.size'] = 10
plt.rcParams['axes.labelsize'] = 10
plt.rcParams['axes.labelweight'] = 'bold'
plt.rcParams['axes.titlesize'] = 10
plt.rcParams['xtick.labelsize'] = 8
plt.rcParams['ytick.labelsize'] = 8
plt.rcParams['legend.fontsize'] = 10
plt.rcParams['figure.titlesize'] = 10
plt.rcParams["savefig.dpi"] = 600
plt.rcParams["savefig.jpeg_quality"] = 95

plt.figure()
plt.yticks(np.arange(0, 200, 10))
plt.ylim(0, 130)
plt.xticks(np.arange(1, 10, 1))
plt.xlim(1, 10)
plt.ylabel('Number of Combos Exceeding Drift Limits')
plt.xlabel('Iteration')

for i, run in enumerate(algo):
    if params[i][3] == 0.25:
        line_25, = plt.plot([ele[0] - 2 for ele in run], [ele[1] for ele in run], linestyle = '-' , linewidth = 0.5, color='k', label='0.25 Mass')
    elif params[i][3] == 0.5:
        line_05, = plt.plot([ele[0] - 2 for ele in run], [ele[1] for ele in run], linestyle = '-.', linewidth = 0.5, color='r', label='0.5 Mass')
    elif params[i][3] == 1.0:
        line_1, = plt.plot([ele[0] - 2 for ele in run], [ele[1] for ele in run], linestyle = '--' , linewidth = 0.5, color='g', label='1.0 Mass')
    else:
        line2, = plt.plot([ele[0] - 2 for ele in run], [ele[1] for ele in run], linestyle = ':', linewidth = 0.5, color='b', label='2.0 Mass')
plt.grid()
plt.legend([line_25, line_05, line_1, line2], ['0.25 Mass', '0.5 Mass', '1.0 Mass', '2.0 Mass'])
plt.savefig(path + 'algo_drift_number.png', dpi=None, facecolor='w', edgecolor='w',
    orientation='portrait', papertype=None, format=None,
    transparent=False, bbox_inches=None, pad_inches=0.1,
    frameon=None, metadata=None)


plt.figure()
plt.yticks(np.arange(0, 8, 0.5))
plt.ylim(1, 5.5)
plt.xticks(np.arange(1, 10, 1))
plt.xlim(1, 10)
plt.ylabel('Drift Exceedance Ratio')
plt.xlabel('Iteration')
for i, run in enumerate(algo):
    if params[i][3] == 0.25:
        line_25, = plt.plot([ele[0] - 2 for ele in run], [ele[2] for ele in run], linestyle = '-' , linewidth = 0.5, color='k', label='0.25 Mass')
    elif params[i][3] == 0.5:
        line_05, = plt.plot([ele[0] - 2 for ele in run], [ele[2] for ele in run], linestyle = '-.', linewidth = 0.5, color='r', label='0.5 Mass')
    elif params[i][3] == 1.0:
        line_1, = plt.plot([ele[0] - 2 for ele in run], [ele[2] for ele in run], linestyle = '--' , linewidth = 0.5, color='g', label='1.0 Mass')
    else:
        line2, = plt.plot([ele[0] - 2 for ele in run], [ele[2] for ele in run], linestyle = ':', color='b', label='2.0 Mass')

plt.grid()
plt.legend([line_25, line_05, line_1, line2], ['0.25 Mass', '0.5 Mass', '1.0 Mass', '2.0 Mass'])
plt.savefig(path + 'algo_drifts.png', dpi=None, facecolor='w', edgecolor='w',
    orientation='portrait', papertype=None, format=None,
    transparent=False, bbox_inches=None, pad_inches=0.1,
    frameon=None, metadata=None)



plt.figure()
plt.yticks(np.arange(0, 2000, 100))
plt.ylim(500, 2000)
plt.xticks(np.arange(1, 10, 1))
plt.xlim(1, 10)
plt.ylabel('Volume [ft3]')
plt.xlabel('Iteration')

for i, run in enumerate(algo):
    if params[i][3] == 0.25:
        line_25, = plt.plot([ele[0] - 2 for ele in run], [ele[3]/12**3 for ele in run], linestyle = '-' , linewidth = 0.5, color='k', label='0.25 Mass')
    elif params[i][3] == 0.5:
        line_05, = plt.plot([ele[0] - 2 for ele in run], [ele[3]/12**3 for ele in run], linestyle = '-.', linewidth = 0.5, color='r', label='0.5 Mass')
    elif params[i][3] == 1.0:
        line_1, = plt.plot([ele[0] - 2 for ele in run], [ele[3]/12**3 for ele in run], linestyle = '--' , linewidth = 0.5, color='g', label='1.0 Mass')
    else:
        line_2, = plt.plot([ele[0] - 2 for ele in run], [ele[3]/12**3 for ele in run], linestyle = ':', color='b', label='2.0 Mass')

plt.grid()
plt.legend([line_25, line_05, line_1, line_2], ['0.25 Mass', '0.5 Mass', '1.0 Mass', '2.0 Mass'])
plt.savefig(path + 'algo_volume.png', dpi=None, facecolor='w', edgecolor='w',
    orientation='portrait', papertype=None, format=None,
    transparent=False, bbox_inches=None, pad_inches=0.1,
    frameon=None, metadata=None)


plt.figure()
plt.xticks(np.arange(300, 3000, 100))
plt.xlim(300, 1000)
plt.yticks(np.arange(400, 3000, 100))
plt.ylim(400, 2300)
plt.xlabel('Steel Frame Weight [kips]')
plt.ylabel('Steel Frame Cost [x $1000]')
for i in range(len(Ws)):
    if params[i][3] == 0.25:
        line_25 = plt.scatter(Ws[i],  np.array(Cs[i])/1000, s = 15, marker = 'o', color='k', label='0.25 Mass')
    elif params[i][3] == 0.5:
        line_05 = plt.scatter(Ws[i],  np.array(Cs[i])/1000, s = 15, marker = 'o', color='r', label='0.5 Mass')
    elif params[i][3] == 1.0:
        line_1 = plt.scatter(Ws[i],  np.array(Cs[i])/1000, s = 15, marker = 'o', color='g', label='1.0 Mass')
    else:
        line_2 = plt.scatter(Ws[i],  np.array(Cs[i])/1000, s = 15, marker = 'o', color='b', label='2.0 Mass')

plt.grid()
plt.legend([line_25, line_05, line_1, line_2], ['0.25 Mass', '0.5 Mass', '1.0 Mass', '2.0 Mass'])
plt.savefig(path + 'Ws_vs_Cs.png', dpi=None, facecolor='w', edgecolor='w',
    orientation='portrait', papertype=None, format=None,
    transparent=False, bbox_inches=None, pad_inches=0.1,
    frameon=None, metadata=None)

plt.figure()
plt.xticks(np.arange(300, 3000, 100))
plt.xlim(300, 1000)
plt.yticks(np.arange(400, 3000, 100))
plt.ylim(400, 2300)
plt.xlabel('Steel Frame Weight [kips]')
plt.ylabel('Steel Frame Cost [x $1000]')
for i in range(len(Ws)):
    if params[i][3] == 0.25:
        line_25 = plt.scatter(Wt[i],  np.array(Ct[i])/1000, s = 15, color='k', label='0.25 Mass')
    elif params[i][3] == 0.5:
        line_05 = plt.scatter(Wt[i],  np.array(Ct[i])/1000, s = 15, color='r', label='0.5 Mass')
    elif params[i][3] == 1.0:
        line_1 = plt.scatter(Wt[i],  np.array(Ct[i])/1000, s = 15, color='g', label='1.0 Mass')
    else:
        line_2 = plt.scatter(Wt[i],  np.array(Ct[i])/1000, s = 15, color='b', label='2.0 Mass')

plt.grid()
plt.legend([line_25, line_05, line_1, line_2], ['0.25 Mass', '0.5 Mass', '1.0 Mass', '2.0 Mass'])
plt.savefig(path + 'Wt_vs_Ct.png', dpi=None, facecolor='w', edgecolor='w',
    orientation='portrait', papertype=None, format=None,
    transparent=False, bbox_inches=None, pad_inches=0.1,
    frameon=None, metadata=None)




plt.figure()
plt.xticks(list(range(0, 800, 50)) + [730])
plt.xlim(0, 730)
plt.yticks(np.arange(0, 3000, 50))
plt.ylim(0, 1000)
plt.xlabel('Steel Section Weight [lb/ft]')
plt.ylabel('Steel Section Erection Cost [$/ft]')

# Quadratic erection cost model: C(w) = a*w^2 + b*w + c  [$/ft] as a function of
# section weight w [lb/ft]. Coefficients fit to RS Means erection productivity data.
a = 0.2 / 144   # quadratic coefficient [$/ft per (lb/ft)^2]
b = 0.0002 / 12  # linear coefficient [$/ft per lb/ft]
c = 80.0         # base erection cost [$/ft] (minimum mobilization + handling cost)
x = list(range(0, 740, 1))
y = [a*w**2 + b*w + c for w in x]

plt.plot(x,y)
plt.grid()
plt.savefig(path + 'erection_cost_vs_weight.png', dpi=None, facecolor='w', edgecolor='w',
    orientation='portrait', papertype=None, format=None,
    transparent=False, bbox_inches=None, pad_inches=0.1,
    frameon=None, metadata=None)

