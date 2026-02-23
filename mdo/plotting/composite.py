"""Parametric composite beam study plotter.

Loads pickled composite optimization results, builds summary tables (cost breakdown,
design parameters, algorithmic failure modes, best design schedule), saves CSVs,
and generates scatter plots (steel weight vs. cost, concrete weight vs. cost, total
weight vs. cost, floor area vs. cost) and ridge plots of the optimal
degree-of-composite-action and stud count distributions across parametric runs.

Expected input:  ./parametric/composite/compositePlotData.pkl
Expected outputs: CSV tables and PNG figures in ./parametric/composite/
"""
import pandas as pd
import numpy as np
import pickle
import matplotlib.pyplot as plt
import scipy.stats as stats
from scipy.stats import norm

# Reading Composite Data
path = './parametric/composite/'
best_design = 5
with open(path + 'compositePlotData.pkl', 'rb') as f:
    data = pickle.load(f)
sec_info = data['sec_info']

# Extracting composite design information
compositeDesignInfo = data['composite_design_info']
params = compositeDesignInfo['params'][0]
sections = compositeDesignInfo['sections']
actions = compositeDesignInfo['actions']
cambers = compositeDesignInfo['cambers']
studs = compositeDesignInfo['studs']
degs = compositeDesignInfo['degs']
failures = compositeDesignInfo['failures']


compositeCostInfo = data['composite_cost_info']
cost_summary = compositeCostInfo['cost_summary']
full_cost_data = compositeCostInfo['composite_full_cost_data']

Ws = np.array([entry['Ws'] for entry in cost_summary]) # Weight of steel
Wc = np.array([entry['Wc'] for entry in cost_summary]) # Weight of concrete
Wt = Ws + Wc # Total weight

Cs = np.array([entry['steel_mat'] + entry['steel_lab'] for entry in cost_summary])
Cc = np.array([entry['concrete_mat'] + entry['concrete_lab'] for entry in cost_summary])
Ct = Cs + Cc


optimal_degs = [[np.sum([degs[i][key]*float(key) for key in degs[i]]) / np.sum([degs[i][key] for key in degs[i]])] for i in range(len(degs))][:32]
optimal_degs = np.array(optimal_degs).flatten()
degs_std = np.array([[np.sum([ (float(key) - optimal_degs[i])**2 for key in degs[i]]) / np.sum([degs[i][key] for key in degs[i]])] for i in range(len(optimal_degs))]).flatten()**0.5
deg_data = []
for deg in degs[:32]:
    single_deg_data = []
    for key in deg.keys():
        single_deg_data += [key]*deg[key]
    deg_data.append(single_deg_data)



optimal_studs = [[np.sum([studs[i][key]*float(key[0] + key[1]) for key in studs[i]]) / np.sum([studs[i][key] for key in studs[i]])] for i in range(len(studs))][:32]
optimal_studs = np.array(optimal_studs).flatten()
studs_std = np.array([[np.sum([ (float(key[0] + key[1]) - optimal_studs[i])**2 for key in studs[i]]) / np.sum([studs[i][key] for key in studs[i]])] for i in range(len(optimal_studs))]).flatten()**0.5
stud_data = []
for stud in studs[:32]:
    single_stud_data = []
    for key in stud.keys():
        single_stud_data += [key[0] + key[1]]*stud[key]
    stud_data.append(single_stud_data)



# Construct algorithmic failure tables
composite_failures_table = pd.DataFrame(columns = ['$M_c$', '$D_c$', '$M_u$', '$D_u$', 'Studs', '$a_0 / g$', '$Vu$'])
for failure in failures:
    composite_failures_table = pd.concat([composite_failures_table, pd.DataFrame([[failure[key] for key in failure.keys()]], columns = composite_failures_table.columns)])

# Construct cost summary table
composite_cost_summary = pd.DataFrame(columns = ['$\bf{W_s}$','$\bf{W_c}$','$\bf{W_t}$', '$\bf{Mat_s}$', '$\bf{Lab_s}$', '$\bf{Mat_c}$', '$\bf{Lab_c}$', 
    '${Lab_s/Mat_s}$', '${Lab_c/Mat_c}$', '$\bf{C_t}$'], dtype=np.float64)
for entry in cost_summary:
    composite_cost_summary = pd.concat([composite_cost_summary, pd.DataFrame([ [entry['Ws'], entry['Wc'], entry['Ws'] + entry['Wc'], entry['steel_mat'], entry['steel_lab'], 
    entry['concrete_mat'], entry['concrete_lab'], entry['steel_lab']/entry['steel_mat'], entry['concrete_lab']/entry['concrete_mat'], entry['steel_mat'] + entry['steel_lab'] +
    entry['concrete_mat'] + entry['concrete_lab']]], columns=composite_cost_summary.columns)])

# Construct full cost breakdown table
composite_full_cost_data = pd.DataFrame(columns = ['Steel Weight', 'Concrete Weight', 'Deck Material', 'Section Material', 'Steel Transportation', 'Stud Material', 'Fireproofing Material', 
    'Reinforcement Material', 'Concrete Material', 'Concrete Transportation', 'W Section Labor', 'Camber Labor', 'Stud Labor', 'Coping Labor', 'Reinforcement Labor',
    'Formwork Labor', 'Vibration Labor', 'Pouring Labor', 'Curing Labor', 'Composite Material Cost', 'Composite Labor Cost', 'Total Composite Cost'])
for i, entry in enumerate(full_cost_data):
    data = [[Ws[i], Wc[i]] + [entry[key] for key in entry] + [cost_summary[i]['steel_mat'] + cost_summary[i]['concrete_mat'], cost_summary[i]['steel_lab'] + cost_summary[i]['concrete_lab'], +
    cost_summary[i]['steel_mat'] + cost_summary[i]['concrete_mat'] + cost_summary[i]['steel_lab'] + cost_summary[i]['concrete_lab']]]
    composite_full_cost_data = pd.concat([composite_full_cost_data, pd.DataFrame(data, columns=composite_full_cost_data.columns)])

labels = ['Steel Material', 'Concrete Material', 'Steel Labor', 'Concrete Labor']
sizes = [composite_cost_summary.iloc[best_design][3], composite_cost_summary.iloc[best_design][5], composite_cost_summary.iloc[best_design][4], composite_cost_summary.iloc[best_design][6]]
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

best_design_summary = pd.concat([best_design_summary, pd.DataFrame({'Design Component': ['Studs'] * len(studs[best_design].keys()), 
    'Label': list(studs[best_design].keys()),
    'Count': [studs[best_design][key] for key in studs[best_design]]}).sort_values('Count',0,False) ])

best_design_summary = pd.concat([best_design_summary, pd.DataFrame({'Design Component': ['Cambers'] * len(cambers[best_design].keys()), 
    'Label': list(cambers[best_design].keys()),
    'Count': [cambers[best_design][key] for key in cambers[best_design]]}).sort_values('Count',0,False) ])



# Construct parameters table
parameters_table = pd.DataFrame(columns = ['$\bf{Y_c}$', '$\bf{h_r}$', 'Actions', '$\bf{C_w}$', '$\bf{Sh}$'])
for entry in params:
    A = 'all'
    if entry[2] == ['none']:
        A = 'none'
    sh = 'no'
    if bool(entry[4]):
        sh = 'yes'
    Cw = 'L'
    if entry[3] == 'normal':
        Cw = 'N'
    entry_str = [str(entry[0]), str(entry[1]), A, Cw, sh]
    parameters_table = pd.concat([parameters_table, pd.DataFrame([entry_str], columns = parameters_table.columns)])


# Saving Table Data
parameters_table.index = range(1, len(parameters_table.index ) + 1)
composite_cost_summary.index = range(1, len(composite_cost_summary.index ) + 1)
composite_full_cost_data.index = range(1, len(composite_full_cost_data.index ) + 1)
composite_failures_table.index = range(1, len(composite_failures_table.index ) + 1)
parameters_table.to_csv(path_or_buf = path + '/parameters.csv')
composite_cost_summary.to_csv(path_or_buf = path + '/cost_summary.csv')
composite_full_cost_data.to_csv(path_or_buf = path + 'full_cost_data.csv')
composite_failures_table.to_csv(path_or_buf = path + '/failures_table.csv')
(composite_cost_summary).T.to_csv(path_or_buf = path + '/cost_summary_T.csv')
(composite_full_cost_data).T.to_csv(path_or_buf = path + '/full_cost_data_T.csv')
(composite_failures_table).T.to_csv(path_or_buf = path + '/failures_table_T.csv')
best_design_summary.to_csv(path_or_buf = path + '/best_design_summary.csv', index=False)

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
plt.yticks(np.arange(200, 1000, 10))
plt.xticks(np.arange(100, 500, 5))
plt.xlabel('Steel Weight [kips]')
plt.ylabel('Total Steel Cost [x $1000]')
plt.scatter(Ws[:32], Cs[:32]/1000, s=15, color='b', label='Composite')
plt.scatter(Ws[32:], Cs[32:]/1000, s=15, color='r', label='Non-composite')
plt.legend(loc = 2)
plt.savefig(path + 'Ws_vs_Cs.png', dpi=None, facecolor='w', edgecolor='w',
    orientation='portrait', papertype=None, format=None,
    transparent=False, bbox_inches=None, pad_inches=0.1,
    frameon=None, metadata=None)

plt.figure()
plt.yticks(np.arange(200, 1000, 20))
plt.xticks(np.arange(0, 3000, 200))
plt.xlabel('Concrete Weight [kips]')
plt.ylabel('Total Concrete Cost [x $1000]')
Wc_c_l = []
Wc_c_n = []
Cc_c_l = []
Cc_c_n = []
for i in range(64):
    if params[i][3] == 'light':
        Wc_c_l.append(Wc[i])
        Cc_c_l.append(Cc[i])
    else:
        Wc_c_n.append(Wc[i])
        Cc_c_n.append(Cc[i])


plt.scatter(Wc_c_l, np.array(Cc_c_l)/1000, s=15, color='g', label='Light weight')
plt.scatter(Wc_c_n, np.array(Cc_c_n)/1000, s=15, color='r',label='Normal weight')
plt.legend(loc = 2)
plt.savefig(path + 'Wc_vs_Cc.png', dpi=None, facecolor='w', edgecolor='w',
    orientation='portrait', papertype=None, format=None,
    transparent=False, bbox_inches=None, pad_inches=0.1,
    frameon=None, metadata=None)

plt.figure()
plt.yticks(np.arange(200, 2000, 20))
plt.xticks(np.arange(0, 3200, 200))
plt.xlabel('Floor Weight [kips]')
plt.ylabel('Total Floor Cost [x $1000]')
Wt_c_l = []
Wt_c_n = []
Wt_nc_l = [] 
Wt_nc_n = []
Ct_c_l = []
Ct_c_n = []
Ct_nc_l = [] 
Ct_nc_n = []

for i in range(32):
    if params[i][3] == 'light':
        Wt_c_l.append(Wt[i])
        Ct_c_l.append(Ct[i])
    else:
        Wt_c_n.append(Wt[i])
        Ct_c_n.append(Ct[i])

for i in range(32, 64):
    if params[i][3] == 'light':
        Wt_nc_l.append(Wt[i])
        Ct_nc_l.append(Ct[i])
    else:
        Wt_nc_n.append(Wt[i])
        Ct_nc_n.append(Ct[i])

plt.scatter(Wt_c_l,  np.array(Ct_c_l)/1000, s = 15, color='r', label='Light composite')
plt.scatter(Wt_c_n, np.array(Ct_c_n)/1000, s = 15, color='g',label='Normal composite')
plt.scatter(Wt_nc_l,  np.array(Ct_nc_l)/1000, s = 15, color='b', label='Light non-composite')
plt.scatter(Wt_nc_n, np.array(Ct_nc_n)/1000, s = 15, color='k',label='Normal non-composite')

plt.legend()
plt.savefig(path + 'Wt_vs_Ct.png', dpi=None, facecolor='w', edgecolor='w',
    orientation='portrait', papertype=None, format=None,
    transparent=False, bbox_inches=None, pad_inches=0.1,
    frameon=None, metadata=None)


plt.figure()
plt.yticks(np.arange(200, 2000, 20))
plt.xticks(np.arange(0, 80000, 8000))
plt.xlabel('Floor Area [ft2]')
plt.ylabel('Total Floor Cost [x $1000]')
plt.scatter([40000]*len(Ct_c_l),  np.array(Ct_c_l)/1000, s = 15, color='r', label='Light composite')
plt.scatter([40000]*len(Ct_c_n), np.array(Ct_c_n)/1000, s = 15, color='g',label='Normal composite')
plt.scatter([40000]*len(Ct_nc_l),  np.array(Ct_nc_l)/1000, s = 15, color='b', label='Light non-composite')
plt.scatter([40000]*len(Ct_nc_n), np.array(Ct_nc_n)/1000, s = 15, color='k',label='Normal non-composite')
plt.legend()
plt.savefig(path + 'Fa_vs_Ct.png', dpi=None, facecolor='w', edgecolor='w',
    orientation='portrait', papertype=None, format=None,
    transparent=False, bbox_inches=None, pad_inches=0.1,
    frameon=None, metadata=None)



# Ridge plot: for each parametric run, fit a Gaussian to the degree-of-composite-action
# distribution, normalize it to unit height, and offset by run index so adjacent ridges
# don't overlap. Scatter dots show raw data; shaded fill shows the fitted distribution.
plt.figure()
fig, ax = plt.subplots()
data = deg_data
for i in range(1, len(optimal_degs) + 1):
    x = np.arange(0, 100, 1)
    mu, std = norm.fit(data[i-1])

    gaussian = stats.norm.pdf(x, mu, std)
    gaussian /= np.max(gaussian)

    mu = np.average(data[i-1])
    sigma = np.std(data[i-1])
    data_exp = np.exp(data[i-1])
    mu_exp = np.exp(mu)
    x_exp = np.exp(x)

    # Also fit lognormal for reference (fitted but not plotted here)
    lognorm_param = stats.lognorm.fit(data_exp, scale=mu_exp)
    t = np.linspace(np.min(x_exp), np.max(x_exp), 100)
    lognorm = (stats.lognorm(*lognorm_param)).pdf(t)
    lognorm /= np.max(lognorm)

    gaussian *= 0.9  # scale so ridge width stays within one unit spacing
    ax.plot(gaussian + i, x, linewidth = 0.5, color = 'r' )
    ax.scatter([i]*len(data[i-1]), data[i-1], s= 5, color='k')

    ax.axvline(x=i, linewidth = 0.1, color = 'k')
    ax.fill_betweenx(y = x, x1 = i, x2 = gaussian + i, color = 'b', alpha = 0.5)

plt.yticks(np.arange(0, 110, 5))
plt.xticks(np.arange(1, 33, 1))
plt.xlabel('Runs considering composite action')
plt.ylabel('Optimal degree of composite action distribution [%]')
plt.savefig(path + 'optimal_degs.png', dpi=None, facecolor='w', edgecolor='w',
    orientation='portrait', papertype=None, format=None,
    transparent=False, bbox_inches=None, pad_inches=0.1,
    frameon=None, metadata=None)



plt.figure()
fig, ax = plt.subplots()
data = stud_data
for i in range(1, len(optimal_studs) + 1):
    x = np.arange(0, 100, 1)
    mu, std = norm.fit(data[i-1])
    gaussian = stats.norm.pdf(x, mu, std)
    gaussian /= np.max(gaussian)

    gaussian /= np.max(gaussian)

    gaussian *= 0.90

    ax.plot(gaussian + i, x, linewidth = 0.5, color = 'r' )
    ax.scatter([i]*len(data[i-1]), data[i-1], s= 5, color='k')
    ax.axvline(x=i, linewidth = 0.1, color = 'k')
    ax.fill_betweenx(y = x, x1 = i, x2 = gaussian + i, color = 'b', alpha = 0.5)

plt.yticks(np.arange(0, 110, 5))
plt.xticks(np.arange(1, 33, 1))
plt.xlabel('Runs considering composite action')
plt.ylabel('Optimal number of stud distributions')
plt.savefig(path + 'optimal_studs.png', dpi=None, facecolor='w', edgecolor='w',
    orientation='portrait', papertype=None, format=None,
    transparent=False, bbox_inches=None, pad_inches=0.1,
    frameon=None, metadata=None)

