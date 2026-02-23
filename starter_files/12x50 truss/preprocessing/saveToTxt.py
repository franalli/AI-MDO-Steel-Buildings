import pandas as pd

SAPINODE = pd.read_csv("SAP_I_Node.csv",encoding='utf-8')
SAPINODE.to_csv("SAP_I_Node.txt",index=False,encoding='utf-8')

