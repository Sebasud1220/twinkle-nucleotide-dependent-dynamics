from style import *
import base64
from lxml import etree as E
p=pd.read_csv('Data/pocket_contacts.csv')
p['set']=p.source.str.startswith('AF3')
p['pid']=p.source+'_'+p.pocket.astype(str)
g=pd.read_csv('Data/ring_geometry.csv')
g['set']=g.source.str.startswith('AF3')
f=plt.figure(figsize=(7.45,6.65))
f.text(.024,.947,'A',weight='bold');f.text(.48,.947,'B',weight='bold');f.text(.55,.947,'Contacts per pocket type',weight='bold')
im=Image.open('Data/pocket_3D_render.png').convert('RGBA')
rgb=Image.new('RGB',im.size,'white');rgb.paste(im,mask=im.getchannel('A'))
ax=f.add_axes([.02,.527,.432,.396]);ax.imshow(rgb);ax.axis('off')
ax=f.add_axes([.708,.153,.264,.746])
keys='T423 T422 S419 R609s K607s R601 R601c F621p G420 H558s K421s G418 K421 R609 P416 D611 T417 E445 K623 Q581 F628p Q445 G612'.split()
rows=[]
for j,key in enumerate(keys):
 code=key[-1] if key[-1].isalpha() else 'h'
 name=key[:4];typ,lab={'s':('saltbridge','salt bridge'),'h':('hbond','H-bond'),'p':('pi_stacking','π stack'),'c':('pi_cation','π–cation')}[code]
 if name in ['K623','F621','F628']:ax.axhspan(j-.46,j+.46,color='#FFF0D7',lw=0)
 ax.text(-.06,j,name+'  '+lab,va='center',ha='right',transform=ax.get_yaxis_transform(),weight='bold' if name in ['K623','F621','F628'] else 'normal')
 for pred,col,mark in [(True,cs['PPGG'],'o'),(False,cs['ΔCTT'],'D')]:
  sub=p[p['set']==pred];n=sub.pid.nunique();assert n==(24 if pred else 5)
  cnt=sub[(sub.num==int(name[1:]))&(sub.type==typ)&(sub.res.str.startswith({'Q':'GLN','E':'GLU'}.get(name[0],'')))].pid.nunique()
  rows.append([name,lab,pred,cnt,n,100*cnt/n])
  ax.plot(100*cnt/n,j+(-.145 if pred else .145),mark,c=col,ms=4.7 if pred else 4,mfc=col if pred else 'white',clip_on=False)
ax.set(ylim=(22.6,-.6),xlim=(-3,103),xticks=[0,25,50,75,100],yticks=[],xlabel='Pockets with contact (%)')
ax.spines['left'].set_visible(False);ax.grid(axis='x',color=guide,lw=.6);ax.set_axisbelow(True)
pd.DataFrame(rows,columns=['residue','type','model','count','pockets','pct']).to_csv('Data/Fig8_contacts.csv',index=False)
ax=f.add_axes([.124,.153,.315,.291]);label(ax,'C','Ring geometry',-.32,1.114)
ax.axhspan(0,30,fc='#EBF1F4')
for (name,pred),z in g.groupby(['res','set']):
 c=cs['PPGG'] if pred else cs['ΔCTT']
 ax.plot(z.centroid_A,z.interplanar_deg,'o' if pred else 'D',ms=4.2,mfc=c if pred else 'white',mec=c)
ax.text(3.32,41,'F621',weight='bold');ax.text(5.68,37,'F628',weight='bold')
ax.set(xlim=(3,7),ylim=(0,76),xticks=[3,4,5,6,7],yticks=[0,20,40,60],xlabel='Centroid separation (Å)',ylabel='Ring angle (°)')
f.legend(handles=[Line2D([],[],ls='none',marker=m,mfc=c if m=='o' else 'white',mec=c,label=s,ms=5) for m,c,s in [('o',cs['PPGG'],'AlphaFold3 · GTP (24 pockets)'),('D',cs['ΔCTT'],'8E2L · ATP (5 pockets)')]],loc='lower center',ncol=2,frameon=False)
save(f,'Fig8_contacts')
# Convert the supplied molecular rendering in the print file as well.
pdf=Path('CMYK/Fig8_contacts.pdf');d=fitz.open(pdf);ref=d[0].get_images()[0][0]
pic=Image.open(io.BytesIO(d.extract_image(ref)['image'])).convert('RGB')
d.update_stream(ref,ImageCms.applyTransform(pic,transform).tobytes())
d.xref_set_key(ref,'ColorSpace','/DeviceCMYK');d.xref_set_key(ref,'DecodeParms','null')
out=d.tobytes(garbage=4,deflate=True);d.close();pdf.write_bytes(out)
