import pandas as pd
S_m = pd.read_csv("SQUARE_metric.csv",encoding='utf-8')
S_i = pd.read_csv("SQUARE_imperial.csv",encoding='utf-8')

R_m = pd.read_csv("ROUND_metric.csv",encoding='utf-8')
R_i = pd.read_csv("ROUND_imperial.csv",encoding='utf-8')

C_m = pd.read_csv("C_metric.csv",encoding='utf-8')
C_i = pd.read_csv("C_imperial.csv",encoding='utf-8')

L_m = pd.read_csv("L_metric.csv",encoding='utf-8')
L_i = pd.read_csv("L_imperial.csv",encoding='utf-8')

W_m = pd.read_csv("W_metric.csv", encoding='utf-8')
W_i = pd.read_csv("W_imperial.csv",encoding='utf-8')

to_keep = list(W_m['EDI_Std_Nomenclature'])
all_secs = list(W_i['AISC_Manual_Label'])
to_delete = [sec for sec in all_secs if sec not in to_keep]