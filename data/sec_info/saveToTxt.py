import pandas as pd

S_m = pd.read_csv("SQUARE_metric.csv",encoding='utf-8')
S_i = pd.read_csv("SQUARE_imperial.csv",encoding='utf-8')

R_m = pd.read_csv("ROUND_metric.csv",encoding='utf-8')
R_i = pd.read_csv("ROUND_imperial.csv",encoding='utf-8')

C_m = pd.read_csv("C_metric.csv",encoding='utf-8')
C_i = pd.read_csv("C_imperial.csv",encoding='utf-8')

L_m = pd.read_csv("L_metric.csv",encoding='utf-8')
L_i = pd.read_csv("L_imperial.csv",encoding='utf-8')

W_m = pd.read_csv("W_metric.csv",encoding='utf-8')
W_i = pd.read_csv("W_imperial.csv",encoding='utf-8')



S_m.to_csv("./metric/SQUARE.txt", index = False,encoding='utf-8')
S_i.to_csv("./imperial/SQUARE.txt", index = False,encoding='utf-8')

R_m.to_csv("./metric/ROUND.txt", index = False,encoding='utf-8')
R_i.to_csv("./imperial/ROUND.txt", index = False,encoding='utf-8')

C_m.to_csv("./metric/C.txt", index = False,encoding='utf-8')
C_i.to_csv("./imperial/C.txt", index = False,encoding='utf-8')

L_m.to_csv("./metric/L.txt", index = False,encoding='utf-8')
L_i.to_csv("./imperial/L.txt", index = False,encoding='utf-8')

W_m.to_csv("./metric/W.txt", index = False,encoding='utf-8')
W_i.to_csv("./imperial/W.txt", index = False,encoding='utf-8')
