from style import *
from scipy.optimize import lsq_linear
from scipy.signal import find_peaks
from matplotlib.backends.backend_pdf import PdfPages
order=['WT','Δtail','PPGG','ΔZBD','Δcap','ΔCTT','ΔPrimase','K623A']
s=pd.read_csv('Data/recordings.csv',dtype={'run':str});s=s[s['sample'].isin(order)&(s.run!='prior')]
p=pd.read_csv('Data/profiles.csv')
r=pd.read_csv('Data/legacy.csv')
series={}
for (g,c),z in r.groupby(['sample','dose']):
 d=z.pivot(index='subunits',columns='file',values='density')
 series[g,c,'Original']=(d.index.values,d.mean(axis=1).values,d.sem(axis=1).fillna(0).values,d.shape[1])
for _,t in s.iterrows():
 m=t.monomer_kDa
 series[t['sample'],t.hexamer_nM,'16 Dec']=(p.kDa.values/m,p[t.run].values*m/5,np.zeros(len(p)),1)
s=s[s['sample']!='Δtail']
data=[]
a50=pd.read_csv('Data/Apo50.csv');counts=a50[a50.use].groupby('sample').size()
k=('ΔPrimase',50,'16 Dec');m=31.6
vals=p[['014','prior']]*m/5
series[k]=(p.kDa.values/m,vals.mean(axis=1).values,vals.sem(axis=1).values,2)
for row in pd.read_csv('Data/S6_original.csv',dtype=str).values:
 g=row[0]
 if g=='ΔPrimase':continue
 for field,j in [('six',4),('higher',5)]:
  if field=='higher' and g not in ['ΔCTT','ΔZBD']:continue
  a=[float(u) for u in row[j].split(' ± ')]
  data.append([g,'Original',field,float(row[1]),int(row[2]),a[0],a[1] if len(a)>1 else np.nan])
for _,t in s[s.passes_count].iterrows():
 data.append([t['sample'],'16 Dec','six',t.hexamer_nM,1,t.pct6,np.nan])
d=pd.DataFrame(data,columns=['sample','series','window','dose','n','pct','se'])
pair=pd.read_csv('Data/recordings.csv').query("sample=='ΔPrimase' and hexamer_nM==50").pct6
d.loc[(d['sample']=='ΔPrimase') & (d.dose==50),['n','pct','se']]=[2,pair.mean(),pair.sem()]
d.to_csv('Data/observations.csv',index=False)
fits=[];lines={}
for key,u in d.groupby(['sample','series','window']):
 x=np.log2(u.dose.values/25);y=u.pct.values
 if len(x)<3:continue
 span=np.ptp(x);t=(x-x.min())/span;X=np.c_[1-t,t]
 a,b=lsq_linear(X,y,bounds=(0,100)).x
 slope=(b-a)/span;pred=a+slope*(x-x.min())
 fits.append([*key,len(x),u.dose.min(),u.dose.max(),a,b,slope,1-sum((y-pred)**2)/sum((y-y.mean())**2),np.sqrt(np.mean((y-pred)**2)),min(a,b)<1e-5])
 lines[key]=([x.min(),x.max()],[a,b])
pd.DataFrame(fits,columns=['sample','series','window','doses','min_nM','max_nM','start_pct','end_pct','pp_per_doubling','R2','RMSE_pp','at_boundary']).round(4).to_csv('Data/Fits.csv',index=False)
def concentration(ax,field,gs):
 u=d[(d.window==field)&d['sample'].isin(gs)]
 for (g,h,w),z in u.groupby(['sample','series','window']):
  alt=g=='Δtail' and h=='16 Dec'
  c=cs[g];mk=marks[order.index(g)]
  if (g,h,w) in lines:ax.plot(*lines[g,h,w],lw=1.45,c=c,ls='-',clip_on=False)
  ax.errorbar(np.log2(z.dose/25),z.pct,yerr=z.se.fillna(0),color=c,fmt=mk,ms=4.6,lw=1,capsize=2,mfc='white' if alt or g=='K623A' else c,clip_on=False)
 ax.set(xticks=range(4),xticklabels=[25,50,100,200],xlim=(-.19,3.19),xlabel='Twinkle (nM hexamer equivalents)')
def heading(x,y,k,title):
 f.text(x,y,k,size=14,weight='bold');f.text(x+.066,y,title,size=10.8,weight='bold')
f=plt.figure(figsize=(8.5,10.5))
gs=f.add_gridspec(8,1,left=.083,right=.48,bottom=.073,top=.916,hspace=.36)
heading(.015,.959,'A','Apo Twinkle at 50 nM hexamer equivalents')
peaks=[]
for j,g in enumerate(order):
 h='16 Dec' if g in ['Δcap','ΔPrimase','K623A'] else 'Original'
 x,y,e,n=series[g,50,h];c=cs[g];sel=x<=15.5;x,y,e=x[sel],y[sel],e[sel]
 ix=find_peaks(y,prominence=.07*max(y))[0];ix=[a for a in ix if x[a]<15.5]
 hits=[]
 for l,b in [(0,3.5),(3.5,8.5),(8.5,15.5)]:
  cand=[a for a in ix if l<=x[a]<b]
  if cand:hits.append(max(cand,key=lambda a:y[a]))
 peaks.extend([[g,h,n,x[a],y[a]] for a in hits])
 ax=f.add_subplot(gs[j])
 for v in [1,2,4,6,12]:ax.axvline(v,c=guide,lw=.8,zorder=0)
 ax.axvspan(5.5,6.5,color='#EAF1F4',lw=0,zorder=-1)
 ax.fill_between(x,np.maximum(y-e,0),y+e,color=c,lw=0,alpha=.22)
 ax.plot(x,y,c=c,lw=1.45)
 ax.scatter(x[hits],y[hits],color=c,s=12,zorder=4)
 ymax=next(v for v in [40,60,80,100,120,150,200] if v>=1.06*max(y+e))
 ax.set(ylim=(0,ymax),yticks=[0,ymax/2,ymax],xlim=(0,15.5),xticks=[0,1,2,4,6,8,10,12,14])
 ax.text(.99,1.035,f'{g}   {n}/{counts[g]}',color=c,size=9.3,weight='bold',transform=ax.transAxes,ha='right',va='top')
 if not j:
  for x0,txt in zip([1,2,4,6,12],['M','D','T','H','12']):ax.text(x0,1.08,txt,transform=ax.get_xaxis_transform(),color=gray,ha='center',weight='bold')
 if j<7:ax.tick_params(labelbottom=False,bottom=False)
 else:ax.set_xlabel('Apparent subunits per particle',labelpad=6)
f.text(.015,.49,'Particles (% per apparent subunit)',rotation=90,va='center',weight='bold',size=10)
f.text(.48,.944,'Shown / eligible',ha='right',color=gray)
heading(.546,.959,'B','Six-subunit window')
ax=f.add_axes([.613,.704,.356,.173]);concentration(ax,'six',order)
ax.set(ylim=(0,68),yticks=[0,20,40,60],ylabel='Particles (%)')
def legend(ax,names,cols):
 handles=[]
 for g in names:
  name=g if g!='Δtail*' else 'Δtail';mk=marks[order.index(name)]
  handles.append(Line2D([],[],marker=mk,color=cs[name],ms=4,ls='none' if g=='K623A' else '-',mfc='white' if g in ('K623A','Δtail*') else cs[name],label='Δtail II' if g=='Δtail*' else g))
 ax.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,1.01),frameon=False,fontsize=8,ncol=cols,handlelength=1,columnspacing=.7,handletextpad=.5,borderaxespad=0)
legend(ax,order,3)
heading(.546,.611,'C','Higher-mass fraction')
ax=f.add_axes([.613,.386,.356,.182]);concentration(ax,'higher',['ΔZBD','ΔCTT']);ax.set(ylim=(20,65),yticks=[20,30,40,50,60],ylabel='Particles (%)');legend(ax,['ΔZBD','ΔCTT'],2)
heading(.546,.293,'D','Peak positions in panel A')
ax=f.add_axes([.633,.073,.336,.195]);ax.set(ylim=(7.6,-.6),xlim=(0,16),yticks=range(8),yticklabels=order,xticks=[0,2,4,6,8,10,12,14,16],xlabel='Apparent subunits per particle')
ax.tick_params(axis='y',length=0)
for x0 in [1,2,4,6,12]:ax.axvline(x0,c=guide,lw=.8,zorder=0)
ax.axvspan(5.5,6.5,color='#EAF1F4',lw=0,zorder=-1)
for i,g in enumerate(order):
 ax.get_yticklabels()[i].set_color(cs[g]);ax.get_yticklabels()[i].set_weight('bold')
 for row in peaks:
  if row[0]==g:
   val=row[3];ax.plot(val,i,'o',ms=5,c=cs[g]);ax.text(val+.26,i,f'{val:.1f}',va='center',size=8)
pd.DataFrame(peaks,columns=['sample','series','n','subunits','height']).to_csv('Data/Peaks.csv',index=False)
save(f,'Fig7_MP')
