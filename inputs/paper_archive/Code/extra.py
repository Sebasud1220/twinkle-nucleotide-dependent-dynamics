from style import *
r=pd.read_csv('Data/Ligands.csv');b=pd.read_csv('Data/Ligand_bins.csv')
f,axes=plt.subplots(7,3,figsize=(7.2,8.45))
f.subplots_adjust(left=.24,right=.972,bottom=.087,top=.88,hspace=.28,wspace=.14)
pairs=[('apo','UTP'),('Fork','UTP + Fork'),('ssDNA','UTP + ssDNA')]
for ax,title in zip(axes[0],['No DNA','Fork DNA','ssDNA']):ax.set_title(title,pad=9)
f.text(.017,.902,'nM hexamer equiv.',weight='bold')
f.legend(handles=[Line2D([],[],c=c,label=n,lw=2) for c,n in [('#798799','Without UTP'),('#1266AF','With UTP')]],ncol=2,loc='upper center',frameon=False)
for j,row in enumerate(axes):
 g=['WT','PPGG'][j%2] if j<6 else 'ΔPrimase'
 dose=[25,50,100,50][j//2]
 yy=row[0].get_position().y0+.027
 f.text(.018,yy,'ABCDEFGH'[j],weight='bold')
 f.text(.052,yy,g,weight='bold',color=cs[g]);f.text(.18,yy,str(dose),ha='right')
 ymax=0
 for m,ax in enumerate(row):

  for i,cond in enumerate(pairs[m]):
   z=r[(r.series=='Ligand series')&(r['sample']==g)&(r.hex_nM==dose)&(r.condition==cond)]
   for l,idx in enumerate(z.id):
    a=b[(b.id==idx)&(b.kDa<1200)]
    col=tint(['#798799','#1266AF'][i],.37*l)
    ax.fill_between(a.kDa,0,a.filtered_smooth,color=col,alpha=.16,lw=0)
    ax.plot(a.kDa,a.filtered_smooth,c=col,lw=1.12)
    ymax=max(ymax,a.filtered_smooth.max())
  ax.set(xlim=(0,1200),xticks=[0,500,1000])
  ax.tick_params(labelbottom=j==6,bottom=j==6,labelleft=m==0,left=m==0)
 for ax in row:
  top=np.ceil(ymax*1.07)
  ax.set(ylim=(0,top),yticks=[0,top])
f.text(.51,.016,'Apparent mass (kDa)',ha='center',weight='bold')
f.text(.5,.947,'Fraction of particles in each 5 kDa bin (%)',ha='center')
save(f,'S20_ligands')
a=pd.read_csv('Data/ATPase.csv');cs['ΔPP']='#657C40'
f,axes=plt.subplots(2,1,figsize=(7.12,6.3));f.subplots_adjust(left=.141,right=.805,top=.88,bottom=.135,hspace=.60)
f.legend(handles=[mpl.patches.Patch(fc=tint(ink,.55),label='−Fork DNA'),mpl.patches.Patch(fc=ink,label='+Fork DNA')],ncol=1,frameon=False,loc='center right',bbox_to_anchor=(1.005,.74),handlelength=1.1,handletextpad=.42)
for j,ax in enumerate(axes):
 label(ax,'AB'[j],['ATP hydrolyzed in 15 min','ATP hydrolysis relative to WT with matching DNA condition'][j],-.14)
 if j:ax.axhline(100,c=gray,ls='-',lw=1)
 keys=['WT','Δtail','PPGG','ΔZBD','Δcap','ΔCTT','ΔPP','ΔPrimase']
 for i,k in enumerate(keys):
  for b,sign in enumerate('-+'):
   y=a[(a.Variant==k)&(a['Fork DNA']==sign)].iloc[0,2:4].values.astype(float)
   if j:y*=100/a[(a.Variant=='WT')&(a['Fork DNA']==sign)].iloc[0,2:4].values.astype(float)
   x=i+(.192 if b else -.192)
   ax.bar(x,y.mean(),.338,fc=cs[k] if b else tint(cs[k],.52))
   err(ax,x,y,cs[k])
   for l in range(2):ax.plot(x+[-.065,.065][l],y[l],['o','D'][l],mfc=shades(cs[k],3)[l*2],mec='white',mew=.65,ms=4,clip_on=False)
 ax.set(xticks=range(8),xticklabels=keys,xlim=(-.5,7.5),ylim=(0,[1400,650][j]),ylabel=['ATP hydrolyzed (pmol)','Hydrolysis (% of WT)'][j])
 plt.setp(ax.get_xticklabels(),rotation=28,ha='right',rotation_mode='anchor')
save(f,'Fig10_ATPase')
