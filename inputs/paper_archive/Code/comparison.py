from style import *
a=pd.read_csv('Data/Updated_fits.csv').set_index('name')
u=pd.read_csv('Data/Nucleotides.csv');p=pd.read_csv('Data/Pi.csv')
hk={'ATP':(.09252,.12528),'GTP':(1.51097,.8121),'UTP':(.1294,.1705),'dATP':(.03872,.05559),'dGTP':(.0224,.06101)}
hi={'ATP':184.5,'GTP':22.6,'UTP':187.6,'dATP':349.9,'dGTP':223.6,'dTTP':8.0}
f,axs=plt.subplots(3,1,figsize=(7.24,6.95))
f.subplots_adjust(top=.89,bottom=.075,left=.163,right=.977,hspace=.45)
for j,ax in enumerate(axs):
 label(ax,'ABC'[j],['Initial unwinding rate at 2 mM','Phosphate release at 2 mM','Half-response concentration'][j],-.145,1.07)
 ax.axhline(0,c=guide,lw=.85);ax.axvline(3.5,c=guide,lw=.7)
 for i,k in enumerate(['ATP','GTP','UTP','CTP','dATP','dGTP','dTTP','dCTP']):
  for m in [0,1]:
   if j<2:
    if j!=m:continue
    z=p[(p.conc_um==2000)&(p.ntp==k)].pi_rate_um_per_min if m else u[(u.uM==2000)&(u.name==k)].rate
    y,e=z.mean(),z.sem()
   else:
    if k not in (hk if m else a.index):continue
    y,e=hk[k] if m else (a.loc[k].rk,a.loc[k].rse)
   c=cs[k.lstrip('d') if k!='dTTP' else 'UTP']
   ax.errorbar(i+(m-.5)*.29*(j==2),y,yerr=e,color=c,fmt='s' if m else 'o',mfc='white' if i>=4 else c,ms=5,capsize=2.5,lw=1.15)
 ax.set(xticks=range(8),xticklabels=['ATP','GTP','UTP','CTP','dATP','dGTP','dTTP','dCTP'],xlim=(-.5,7.5),ylabel=['Rate (%/min)','Rate (µM/min)','Midpoint (mM)'][j],ylim=[(-.1,1.7),(-.24,.52),(-.34,2.55)][j])
f.legend(handles=[Line2D([],[],ls='none',marker=m,c=ink,label=l) for m,l in [('o','Unwinding'),('s','Phosphate release')]],ncol=2,loc='upper center',frameon=False)
save(f,'FigS05')
f,axs=plt.subplots(1,2,figsize=(7.32,3.94));f.subplots_adjust(left=.112,right=.963,top=.862,bottom=.187,wspace=.25)
for j,ax in enumerate(axs):
 label(ax,'AB'[j],['rNTPs','dNTPs'][j],-.19,1.08)
 ax.fill([0,400,0],[0,20,20],c='#DFEFEB');ax.fill([0,400,400],[0,20,0],c='#FAEDE2')
 ax.plot([0,400],[0,20],c='#ABBAC0',lw=1)
 ax.set(xlim=(0,400),ylim=(0,20),yticks=range(0,21,5),xlabel='Hydrolysis index (1/(M·s))')
 if not j:ax.set_ylabel('Unwinding index (0.001/(M·s))')
 for k in list(hi)[j*3:j*3+3]:
  x=hi[k];y=a.loc[k].indexval;c=cs['UTP' if k=='dTTP' else k.lstrip('d')]
  ax.plot(x,y,'D' if j else 'o',color=c,ms=5)
  ax.text(x+(-15 if x>270 else 15),y,k,va='center',ha='right' if x>270 else 'left',weight='bold',color=c)
save(f,'FigS19')
