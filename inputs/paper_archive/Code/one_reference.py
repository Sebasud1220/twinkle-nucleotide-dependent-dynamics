from style import *
src=pd.read_csv('Data/Nucleotides.csv');wt=src[src.name=='UTP'].copy()
wt['uM']=wt.uM.replace(62,62.5)
v=pd.read_csv('Archive/variants.csv');v=v[v.construct!='WT']
v=pd.concat([v,pd.DataFrame(dict(utp_um=wt.uM,construct='WT',source_label='WT nucleotide series, UTP',replicate=wt.rep.str[1:].astype(int),fraction_unwound=wt.endpoint/100))])
v.to_csv('Data/variants.csv',index=False)
m=pd.read_csv('Data/Maximum.csv')
c=wt.groupby('uM').endpoint.mean().idxmax();ys=wt[wt.uM==c].endpoint
m.loc[m.label=='WT',['mM','n','mean_pct','SE','rep1','rep2','rep3']]=[c/1000,len(ys),ys.mean(),ys.sem(),*ys]
m.to_csv('Data/Maximum.csv',index=False)
t=pd.read_csv('Archive/ConstructFits.csv');t=t[~((t.construct=='WT')&(t.response=='endpoint'))]
t.to_csv('Data/ConstructFits.csv',index=False)
