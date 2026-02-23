import pandas as pd

SAPIMEMBER = pd.read_csv("SAP_I_Member.csv",encoding='utf-8')
SAPINODE = pd.read_csv("SAP_I_Node.csv",encoding='utf-8')

SAPIMEMBER.to_csv("SAP_I_Member.txt",index=False,encoding='utf-8')
SAPINODE.to_csv("SAP_I_Node.txt",index=False,encoding='utf-8')

