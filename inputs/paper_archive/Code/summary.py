from style import *
w=pd.read_csv('Data/assembly_unwinding.csv').set_index('construct')
f,axes=plt.subplots(1,3,figsize=(7.6,3.75))
f.subplots_adjust(left=.14,right=.978,wspace=.34,bottom=.197,top=.804)
for j,ax in enumerate(axes):
 label(ax,'ABC'[j],['Apo six-subunit','0.5 mM UTP','UTP plateau'][j],-.19,1.12)
 ax.set(xlim=(0,[65,100,100][j]),ylim=(6.55,-.6),yticks=range(7),yticklabels=order[:-1] if not j else [],xlabel=['Particles (%)','Unwound (%)','Unwound (%)'][j])
 ax.tick_params(axis='y',length=0)
 for h in range(6):ax.axhline(h+.5,lw=.6,c=guide)
 for t,g in enumerate(order[:-1]):
  row=w.loc[g];val,unc=[(row.apo6_pct,row.apo_SE),(row.endpoint_500uM_pct,row.endpoint_SE),(row.plateau_pct,row.fit_SE)][j]
  if np.isfinite(val):ax.errorbar(val,t,xerr=unc if np.isfinite(unc) else None,fmt=marks[t],c=cs[g],capsize=2,ms=5,clip_on=False)
  else:ax.text(4,t,'Separate fit' if g=='ΔPrimase' else 'Unresolved',va='center',color=ink)
save(f,'Supp_assembly')
d=pd.read_csv('Data/Maximum.csv')
d=d[d.comparison=='Highest observed mean'];d.to_csv('Data/Maximum.csv',index=False)
f,axes=plt.subplots(1,2,figsize=(7.2,4.1));f.subplots_adjust(left=.116,right=.923,wspace=.72,bottom=.19,top=.786)
f.text(.036,.946,'Highest observed mean fraction unwound',weight='bold')
for i,ax in enumerate(axes):
 label(ax,'AB'[i],['WT nucleotides','UTP variants'][i],-.3,1.07)
 keys=nt if not i else order[:-1]
 for j,g in enumerate(keys):
  row=d[d.series==['WT nucleotides','UTP variants'][i]].set_index('label').loc[g]
  ys=row.iloc[-3:].dropna().astype(float).values
  ax.barh(j,ys.mean(),.63,color=cs[g])
  ax.scatter(ys,j+np.linspace(-.17,.17,len(ys)),s=12,ec='white',fc=shades(cs[g],len(ys)),lw=.5,zorder=4)
  err(ax,j,ys,cs[g],True)
  ax.text(1.12,j,'%g'%row.mM,transform=ax.get_yaxis_transform(),ha='center',va='center')
 ax.text(1.12,1.07,'mM',weight='bold',ha='center',transform=ax.transAxes)
 ax.set(yticks=range(len(keys)),yticklabels=keys,xlim=(0,100),ylim=(len(keys)-.45,-.55),xlabel='Fraction unwound (%)')
 ax.tick_params(axis='y',length=0)
save(f,'Supp_maximum')
