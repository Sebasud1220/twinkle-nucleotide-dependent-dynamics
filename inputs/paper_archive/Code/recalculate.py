from style import *
from scipy.optimize import curve_fit
from scipy.stats import ttest_1samp
d=pd.read_csv('Data/Nucleotides.csv')
d.uM=d.uM.replace(62,62.5)
rows=[]
def hill(x,b,a,k,h):return b+(a-b)*x**h/(k**h+x**h)
for k,z in d.groupby('name'):
 if k in ['CTP','dCTP']:continue
 f=[]
 for key in ['endpoint','rate']:
  v=z[key]/100
  par,cov=curve_fit(hill,z.uM/1000,v,p0=[v.min(),v.max(),1,2],bounds=([0,0,.001,.3],[1,1,20,6]),maxfev=50000)
  f.extend([par[2],np.sqrt(cov[2,2]),par[1]*100,par[3]])
 per=par[1]/720
 rows.append([k,*f,per*1e5,per*1e6/par[2]])
a=pd.DataFrame(rows,columns='name ek ese ep eh rk rse rate rh per indexval'.split()).sort_values('indexval',ascending=False)
print(a.round(4).to_string(index=False));a.to_csv('Data/Updated_fits.csv',index=False)
v=pd.read_csv('Data/variants.csv').dropna()
rows=[]
for k,z in v.groupby('construct'):
 if k=='WT':
  top=a[a.name=='UTP'].iloc[0]
  y=z.fraction_unwound;x=z.utp_um/1000
  par,cov=curve_fit(hill,x,y,p0=[y.min(),y.max(),1,2],bounds=([0,0,.001,.3],[1,1,20,6]),maxfev=50000)
  rows.append([k,top.ep,top.ek,100*np.sqrt(cov[1,1]),top.ese,1-np.sum((y-hill(x,*par))**2)/np.sum((y-y.mean())**2)])
  continue
 if k in ['Δcap','ΔCTT']:continue
 x=z.utp_um/1000;y=z.fraction_unwound*100
 def sat(x,a,k):return a*x/(x+k)
 par,cov=curve_fit(sat,x,y,p0=[50,1],bounds=(0,np.inf))
 rows.append([k,*par,*np.sqrt(np.diag(cov)),1-np.sum((y-sat(x,*par))**2)/np.sum((y-y.mean())**2)])
t=pd.DataFrame(rows,columns=['name','plateau','K','seP','seK','R2']);print(t);t.to_csv('Data/Variant_errors.csv',index=False)
w=pd.read_csv('Data/assembly_unwinding.csv')
for i,r in t.iterrows():w.loc[w.construct==r['name'],['plateau_pct','fit_SE']]=[r.plateau,r.seP]
y=v[(v.construct=='WT')&(v.utp_um==500)].fraction_unwound*100
w.loc[w.construct=='WT',['endpoint_500uM_pct','endpoint_SE']]=[y.mean(),y.sem()]
w.to_csv('Data/assembly_unwinding.csv',index=False)
p=pd.read_csv('Data/Pi.csv');print(p[p.conc_um>=500].groupby('ntp').pi_rate_um_per_min.apply(lambda g:ttest_1samp(g,0).pvalue))
print(d[d.uM==2000].groupby('name').rate.mean())
