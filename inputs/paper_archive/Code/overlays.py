from pathlib import Path
exec(Path(__file__).resolve().with_name('draw.py').read_text().split('data=[]')[0])
def shade(g,t):
 c=np.array(mpl.colors.to_rgb(cs[g]))
 return c*(1-t)+t if t>0 else c*(1+t)
figs=[]
rows=[]
for dose in [25,100,200]:
 f,axs=plt.subplots(4,2,figsize=(7.15,9.1))
 f.subplots_adjust(left=.105,right=.976,top=.916,bottom=.081,wspace=.245,hspace=.57)
 f.text(.105,.965,'Apo Twinkle',weight='bold',size=14)
 f.text(.976,.965,f'{dose} nM hexamer equivalents',ha='right',weight='bold',size=12)
 for j,g in enumerate(order):
  ax=axs.flat[j]
  zz=r[(r['sample']==g)&(r.dose==dose)&(~r.file.str.contains('007_25 nM Hexamer_ZBD'))]
  runs=list(zz.groupby('file'))
  new=s[(s['sample']!='Δtail')&(s['sample']==g)&(s.hexamer_nM==dose)]
  ax.set_title(chr(j+65)+'    '+g,color=cs[g],loc='left',size=11,weight='bold',pad=6)
  if not runs and not len(new):
   ax.axis('off');ax.text(.5,.5,'No qualifying trace' if g!='K623A' else 'Not measured',transform=ax.transAxes,color=gray,ha='center');continue
  for x in (1,2,4,6,12):ax.axvline(x,color=guide,lw=.6,zorder=0)
  for k,(name,a) in enumerate(runs):
   tint={1:[0],2:[.42,-.11],3:[.57,.12,-.23]}[len(runs)][k]
   ax.fill_between(a.subunits,0,a.density,color=shade(g,tint),alpha=.15,lw=0,zorder=1)
   ax.plot(a.subunits,a.density,lw=1.18,c=shade(g,tint))
   rows.append([dose,g,k+1,name,a.scale.iloc[0]])
  for _,t in new.iterrows():
   x,y,_,_=series[g,dose,'16 Dec'];sel=x<=15.5
   ax.fill_between(x[sel],0,y[sel],color=cs[g],alpha=.17,lw=0)
   ax.plot(x[sel],y[sel],c=shade(g,-.35 if runs else 0),lw=1.3)
   rows.append([dose,g,'16 Dec',t.file,1.])
  txt='n = '+str(len(runs)) if runs else ''
  if len(new):txt='n = '+str(len(runs)+1) if t.passes_count else 'Low count'
  ax.set_title(txt,loc='right',size=8,pad=6)
  ax.set(xlim=(0,15.5),xticks=[1,2,4,6,8,10,12,14],ylim=(0,None))
 f.text(.022,.51,'Particles (% per apparent subunit)',rotation=90,va='center',weight='bold',size=11)
 f.text(.54,.027,'Apparent subunits per particle',ha='center',weight='bold',size=11)
 save(f,'Supp_Apo_'+str(dose))
a=pd.read_csv('Data/Apo50.csv');bins=pd.read_csv('Data/Apo50_bins.csv')
f,axs=plt.subplots(4,2,figsize=(7.15,9.1))
f.subplots_adjust(left=.112,right=.97,top=.913,bottom=.08,wspace=.24,hspace=.54)
f.text(.11,.965,'Apo Twinkle',weight='bold');f.text(.97,.965,'50 nM hexamer equivalents',ha='right',weight='bold')
for j,g in enumerate(order):
 ax=axs.flat[j];q=a[a.use & (a['sample']==g)]
 ax.set_title(chr(j+65)+'    '+g,color=cs[g],loc='left');ax.set_title('n = '+str(len(q)),loc='right')
 for i,(_,t) in enumerate(q.iterrows()):
  u=bins[(bins.id==t.id)&(bins.kDa<1200)]
  col=shade(g,{1:[0],2:[.41,-.14],3:[.54,.09,-.25]}[len(q)][i])
  ax.fill_between(u.kDa,0,u.filtered_smooth,color=col,alpha=.14,lw=0)
  ax.plot(u.kDa,u.filtered_smooth,c=col,lw=1.18)
  rows.append([50,g,i+1,t.source,1.])
 ax.set(xlim=(0,1200),xticks=[0,300,600,900,1200],ylim=(0,None))
f.text(.025,.51,'Particles per 5 kDa bin (%)',rotation=90,va='center',weight='bold')
f.text(.54,.027,'Instrument-calibrated mass (kDa)',ha='center',weight='bold')
save(f,'Supp_Apo_50')
pd.DataFrame(rows,columns=['nM','sample','trace_light_to_dark','file','scale']).to_csv('Data/Trace_key.csv',index=False)
