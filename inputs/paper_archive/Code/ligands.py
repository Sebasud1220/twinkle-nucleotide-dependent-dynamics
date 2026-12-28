from pathlib import Path
exec(Path(__file__).resolve().with_name('overlays.py').read_text().split('figs=[]')[0])
r=pd.read_csv('Data/Ligands.csv');b=pd.read_csv('Data/Ligand_bins.csv')
for j,(session,gs,conditions,dose) in enumerate([('Earlier ligands',['WT','Δtail','ΔZBD','ΔCTT'],['UTP','Fork'],50),('Ligand series',['WT','PPGG'],['apo','UTP'],100)]):
 f,axs=plt.subplots(len(gs),2,figsize=(7.15,9.1 if not j else 5.8))
 f.subplots_adjust(left=.1,right=.97,top=.91 if not j else .84,bottom=.083 if not j else .141,wspace=.23,hspace=.57)
 f.text(.1,.96 if not j else .93,f'Repeated recordings   /   {dose} nM hexamer equivalents',size=12,weight='bold')
 for i,g in enumerate(gs):
  for m,cond in enumerate(conditions):
   ax=axs[i,m]
   sub=r[(r.series==session)&(r['sample']==g)&(r.condition==cond)&(r.hex_nM==dose)]
   ax.set_title(g+'   /   '+cond,loc='left',weight='bold',color=cs[g],size=10)
   for k,(_,t) in enumerate(sub.iterrows()):
    u=b[(b.id==t.id)&(b.kDa<1200)]
    ax.fill_between(u.kDa,0,u.filtered_smooth,color=cs[g],alpha=.10,lw=0)
    ax.plot(u.kDa,u.filtered_smooth,c=shade(g,([.46,-.18] if j else [.54,.08,-.25])[k]),lw=1.35,ls='-',label=t.id+(' (low count)' if t.flag=='Low count' else ''))
   ax.legend(fontsize=7.4,frameon=False,loc='upper right')
   ax.set(xlim=(0,1200),ylim=(0,None))
 f.text(.023,.5,'Particles (% per 5 kDa bin)',rotation=90,va='center',weight='bold',size=11)
 f.text(.54,.028,'Apparent mass (kDa)',ha='center',weight='bold',size=11)
 save(f,'Supp_Ligand_'+str(dose))
