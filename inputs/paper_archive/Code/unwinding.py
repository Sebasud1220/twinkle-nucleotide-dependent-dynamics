from style import *
from scipy.optimize import curve_fit
data=pd.read_csv('Data/Nucleotides.csv')
data['dose']=data.uM.replace(62,62.5)/1000
v=pd.read_csv('Data/variants.csv').rename(columns={'construct':'name'}).dropna(subset=['fraction_unwound']);v['dose']=v.utp_um/1000;v['endpoint']=100*v.fraction_unwound
p=pd.read_csv('Data/Primase_wells.csv').rename(columns={'series':'name'})
v=pd.concat([v,p],ignore_index=True)
rows=[];fits=[]
def vals(d,k,field,dose):
 a=d[d.name==k]
 if dose=='max':dose=a.groupby('dose')[field].mean().idxmax()
 return a[a.dose==dose][field].to_numpy(),dose
def bars(ax,d,keys,dose,field='endpoint',norm=False):
 for j,k in enumerate(keys):
  y,c=vals(d,k,field,dose);ref=1
  if norm:ref=vals(d,keys[0],field,dose)[0].mean()/100
  y=y/ref;col=cs[k]
  ax.barh(j,y.mean(),height=.64,color=col)
  ax.scatter(y,j+np.linspace(-.16,.16,len(y)),s=12,facecolors=shades(col,len(y)),edgecolors='white',lw=.5,zorder=3,clip_on=False)
  err(ax,j,y,col,True)
  if dose=='max':ax.text(1.06,j,'%g'%c,va='center',ha='center',transform=ax.get_yaxis_transform())
  rows.append([field,k,c,dose,norm,keys[0],len(y),y.mean(),*y])
 ax.set(yticks=range(len(keys)),yticklabels=keys,ylim=(len(keys)-.42,-.58));ax.tick_params(axis='y',length=0,pad=4)
 if dose=='max':ax.text(1.06,1.035,'mM',weight='bold',ha='center',transform=ax.transAxes)
def hill(x,b,a,k,h):return b+(a-b)*x**h/(k**h+x**h)
for rate in [False,True]:
 field='rate' if rate else 'endpoint'
 f=plt.figure(figsize=(7.12,8.05))
 for j,y in enumerate([.761,.529,.297,.065]):
  ax=f.add_axes([.114,y,.371,.162]);a,b=nt[2*j:2*j+2];col=cs[a]
  label(ax,'ABCD'[j],a+' / '+b,-.16,1.08,col)
  for i,k in enumerate([a,b]):
   z=data[data.name==k];u=z;x=np.linspace(.0625,8,500)
   if j==3:pred=x*0+u[field].mean()
   else:
    pars=curve_fit(hill,u.dose,u[field]/100,p0=[u[field].min()/100,u[field].max()/100,1,2],bounds=([0,0,.001,.3],[1,1,20,6]),maxfev=50000)[0]
    pred=hill(x,*pars)*100;fits.append([k,field,*pars])
   ax.plot(x,pred,c=tint(col,.38*i),ls='-',lw=1.45)
   points(ax,z.dose,z[field],tint(col,.28*i),i)
  ax.set(xlim=(0,8.35),xticks=[0,2,4,6,8],ylim=(0,2 if rate else 70),yticks=[0,1,2] if rate else [0,30,60])
  if j==3:ax.set_xlabel('Nucleotide (mM)')
 f.text(.017,.49,'Initial unwinding rate (%/min)' if rate else 'Fraction unwound (%)',rotation=90,ha='center',va='center',weight='bold')
 f.legend(handles=[Line2D([],[],c=ink,marker='o',markersize=4,ls=ls,mfc=mc,label=k) for k,ls,mc in [('rNTP','-',ink),('dNTP','-','white')]],ncol=2,loc='upper left',bbox_to_anchor=(.08,.995),handlelength=1.65,borderpad=.15,columnspacing=1.1,frameon=False)
 if not rate:
  for j,(dose,txt,lim) in enumerate([(.0625,'62.5 µM',5),(2,'2 mM',60)]):
   ax=f.add_axes([.65,[.604,.129][j],.316,.318])
   label(ax,'EF'[j],'WT at '+txt,-.28,1.04)
   bars(ax,data,nt,dose);ax.set(xlim=(0,lim),xlabel='Fraction unwound (%)')
 else:
  for j,(dose,name,lim) in enumerate([('max','Highest mean rate',2),(2,'Rate at 2 mM',1.8)]):
   ax=f.add_axes([.65,[.604,.129][j],.265 if not j else .316,.318])
   label(ax,'EF'[j],name,-.39 if not j else -.28,1.04);bars(ax,data,nt,dose,'rate')
   ax.set(xlim=(0,lim),xlabel='Initial rate (%/min)')
 save(f,'Fig3_rates' if rate else 'Fig2_endpoints')
pd.DataFrame(fits,columns=['nucleotide','response','bottom','top','K_mM','h']).to_csv('Data/NucleotideFits.csv',index=False)
t=pd.read_csv('Data/ConstructFits.csv')
def model(g,x,subset='all',k='endpoint'):
 if g=='WT' and k=='endpoint':
  return 100*hill(x,*next(row[2:] for row in fits if row[:2]==['UTP','endpoint']))
 z=t[(t.construct==g)&(t.response==k)&(t.subset==subset)].iloc[0];a,b,h=z.iloc[-3:]
 if z.model=='constant':return a+x*0
 if z.model=='hill':return a*x**h/(b**h+x**h)
 return a*x/(b+x+(h*x*x if z.model=='inhib' else 0))
def broken(f,x,y,w,h,norm=False):
 keys=order[:-1];bot,top=(800,2000) if norm else (25,60)
 ax=f.add_axes([x,y,w,h*.63]);bx=f.add_axes([x,y+h*.69,w,h*.31])
 for i,k in enumerate(keys):
  z,dose=vals(v,k,'endpoint',.0625);z=z/(vals(v,'WT','endpoint',.0625)[0].mean()/100 if norm else 1)
  assert all((z<=bot)|(z>=top))
  ax.bar(i,min(z.mean(),bot),.68,color=cs[k])
  if z.mean()>top:bx.bar(i,z.mean()-top,.68,bottom=top,color=cs[k])
  err(ax if z.mean()<=bot else bx,i,z,cs[k])
  for l,(xx,yy) in enumerate(zip(np.linspace(i-.145,i+.145,len(z)),z)):
   (ax if yy<=bot else bx).scatter(xx,yy,s=12,ec='white',fc=shades(cs[k],len(z))[l],lw=.5,zorder=4)
  rows.append(['endpoint',k,dose,dose,norm,'WT',len(z),z.mean(),*z])
 for a in [ax,bx]:a.set_xlim(-.55,6.55)
 ax.set(ylim=(0,bot),xticks=range(7),xticklabels=keys,yticks=[0,400,800] if norm else [0,10,20]);plt.setp(ax.get_xticklabels(),rotation=47,ha='right',rotation_mode='anchor')
 bx.set(ylim=(top,2900 if norm else 90),xticks=[],yticks=[2000,2800] if norm else [60,80]);bx.spines['bottom'].set_visible(False)
 for a,k in [(ax,1),(bx,0)]:a.plot([-.017,.017],[k-.025*h/a.get_position().height,k+.025*h/a.get_position().height],c=ink,lw=1,clip_on=False,transform=a.transAxes)
 return bx
def high(ax,norm=False):
 for i,k in enumerate(order[:-1]):
  z,dose=vals(v,k,'endpoint',2);z=z/(vals(v,'WT','endpoint',2)[0].mean()/100 if norm else 1)
  ax.bar(i,z.mean(),.68,color=cs[k]);ax.scatter(np.linspace(i-.145,i+.145,len(z)),z,s=12,ec='white',fc=shades(cs[k],len(z)),lw=.5,zorder=4)
  err(ax,i,z,cs[k])
  rows.append(['endpoint',k,dose,dose,norm,'WT',len(z),z.mean(),*z])
 ax.set(ylim=(0,245 if norm else 100),xticks=range(7),xticklabels=order[:-1],xlim=(-.55,6.55))
 plt.setp(ax.get_xticklabels(),rotation=47,ha='right',rotation_mode='anchor')
f=plt.figure(figsize=(7.12,8.25))
for j,g in enumerate(order[:-1]):
 x=.10+(j%2)*.262;y=[.774,.548,.322,.068][j//2];ax=f.add_axes([x,y,.202 if j<6 else .453,.153 if j<6 else .167])
 label(ax,'ABCDEFG'[j],g,-.24 if j<6 else -.085,1.105,cs[g])
 xx=np.linspace(.0625,8,450);z=v[v.name==g]
 if j in [1,3,6]:ax.plot(xx,model('WT',xx),c='#A6B4BC',lw=1.1)
 if j==6:
  xx=np.linspace(.0625,8,500)
 ax.plot(xx,model(g,xx),c=cs[g],lw=1.4)
 points(ax,z.dose,z.endpoint,cs[g])
 ax.set(xlim=(0,8.35),xticks=[0,4,8],ylim=(0,102),yticks=[0,50,100])
 if j in [2,4,5]:
  lim={2:26,4:26,5:4}[j];ax.set(ylim=(0,lim),yticks=[0,10,20] if j!=5 else [0,2,4])
 if j==6:
  ax.set_xlabel('UTP (mM)')
  a=f.add_axes([.625,.066,.332,.161]);label(a,'J','ΔPrimase initial rate (%/min)',-.145,1.1)
  xx=np.linspace(.0625,.5,240);a.plot(xx*1000,model(g,xx,'all','rate'),color=cs[g]);a.plot(xx*1000,model('WT',xx,k='rate'),color=cs['WT']);a.text(375,.35,'WT',color=cs['WT'],weight='bold')
  q=z[z.dose<=.5];points(a,q.dose*1000,q.rate,cs[g]);a.set(xlim=(0,516),ylim=(0,1.8),xticks=[0,250,500],yticks=[0,.8,1.6],xlabel='UTP (µM)')
f.text(.015,.55,'Fraction unwound (%)',rotation=90,ha='center',va='center',weight='bold')
f.text(.10,.974,'UTP titrations',weight='bold')
f.text(.622,.974,'Fraction unwound (%)',weight='bold')
a=broken(f,.65,.703,.316,.214);label(a,'H','62.5 µM UTP',-.225,1.23)
a=f.add_axes([.65,.368,.316,.214]);high(a);label(a,'I','2 mM UTP',-.225,1.08)
save(f,'Fig4_variants')
f=plt.figure(figsize=(7.12,7.4))
for j,(dose,name) in enumerate([(.0625,'62.5 µM'),(2,'2 mM')]):
 x=.12+j*.49;ax=f.add_axes([x,.569,.35,.308]);label(ax,'AB'[j],name+' nucleotide',-.27,1.07)
 bars(ax,data,nt,dose,norm=True);ax.set_xlim(0,180 if j==0 else 250);ax.axvline(100,ls='-',color=ink,lw=.9)
 ax.set_xlabel('Unwinding (% of ATP)')
 ax=broken(f,x,.137,.35,.243,True) if not j else f.add_axes([x,.137,.35,.243])
 if j:high(ax,True)
 label(ax,'CD'[j],name+' UTP',-.27,1.22 if not j else 1.07)
f.text(.03,.96,'WT unwinding relative to ATP at the same dose',weight='bold');f.text(.03,.448,'Variant unwinding relative to WT with UTP at the same dose',weight='bold')
f.text(.018,.244,'Unwinding (% of WT)',rotation=90,va='center')
save(f,'Supp_relative_unwinding')
pd.DataFrame(rows,columns=['response','group','mM','comparison','relative','reference','n','mean','rep1','rep2','rep3']).to_csv('Data/Bar_values.csv',index=False)
wt=pd.read_csv('Data/WT_rates.csv')
f,axs=plt.subplots(1,3,figsize=(7.35,3.24))
f.subplots_adjust(left=.103,right=.974,bottom=.29,top=.80,wspace=.28)
for j,ax in enumerate(axs):
 g=['WT','ΔPrimase','ΔPrimase'][j]
 label(ax,'ABC'[j],['WT','ΔPrimase','Low UTP'][j],-.215,1.10,cs[g] if j!=2 else ink)
 for key,df in [('WT',wt),('ΔPrimase',p)]:
  if j!=2 and key!=g:continue
  mx=.5 if j==2 else 8;mult=1000 if j==2 else 1
  xx=np.linspace(.0625,mx,450)
  ax.plot(xx*mult,model(key,xx,'all','rate'),color=cs[key],lw=1.55)
  z=df[df.dose<=mx];points(ax,z.dose*mult,z.rate,cs[key])
 ax.set(xlim=(0,1.05*mx*mult),xticks=[0,250,500] if j==2 else [0,2,4,6,8],ylim=(0,1.85),yticks=[0,.4,.8,1.2,1.6],xlabel='UTP (µM)' if j==2 else 'UTP (mM)')
 if j:ax.set_yticklabels([])
 else:ax.set_ylabel('Initial rate (%/min)')
f.legend(handles=[Line2D([],[],color=cs[k],label=k) for k in ['WT','ΔPrimase']],frameon=False,ncol=2,loc='lower center')
save(f,'FigS22')
