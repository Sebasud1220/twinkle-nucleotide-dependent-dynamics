import os,re,io,fitz,numpy as np,pandas as pd,matplotlib as mpl
from pathlib import Path
from functools import lru_cache
from PIL import ImageCms,Image
from flat import flat
os.chdir(Path(__file__).resolve().parent.parent)
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
ink='#192D3C';gray='#647483';guide='#D5DFE3'
order=['WT','Δtail','PPGG','ΔZBD','Δcap','ΔCTT','ΔPrimase','K623A']
cs=dict(zip(order,['#25394B','#008569','#1266AF','#5CA4CF','#DB8700','#BC4507','#92548D','#55555A']))
nt=['ATP','dATP','GTP','dGTP','UTP','dTTP','CTP','dCTP']
def tint(c,t):return tuple(np.array(mpl.colors.to_rgb(c))*(1-t)+t)
for i,k in enumerate(nt):cs[k]=tint(['#1266AF','#008569','#BC4507','#855597'][i//2],.49 if i%2 else 0)
marks=['o','s','^','D','v','P','h','X']
mpl.rcParams.update({'font.family':'Arial','font.size':10,'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':ink,'axes.labelcolor':ink,'axes.linewidth':.85,'text.color':ink,'xtick.color':ink,'ytick.color':ink,'pdf.fonttype':42,'xtick.labelsize':10,'ytick.labelsize':10,'axes.titlesize':10,'axes.labelsize':10,'axes.titleweight':'bold','axes.titlecolor':ink,'xtick.major.size':3,'ytick.major.size':3,'axes.labelpad':4,'legend.fontsize':10,'lines.solid_capstyle':'round'})
profile=Path(os.getenv('CMYK_ICC','/Library/Application Support/Adobe/Color/Profiles/Recommended/CoatedFOGRA39.icc'))
transform=ImageCms.buildTransform(ImageCms.createProfile('sRGB'),str(profile),'RGB','CMYK')
@lru_cache(None)
def convert(s):
 vals=list(map(float,s.split()[:-1]));c=vals*3 if len(vals)==1 else vals
 if c==[1]*3:v=[0]*4
 elif c==[0]*3 or all(abs(a-b)<.006 for a,b in zip(c,mpl.colors.to_rgb(ink))):v=[0,0,0,1]
 else:v=np.array(ImageCms.applyTransform(Image.new('RGB',(1,1),tuple(round(255*x) for x in c)),transform).getpixel((0,0)))/255
 return ' '.join('%.4f'%a for a in v)+(' K' if s[-1].isupper() else ' k')
pattern=r'(?<!\S)(?:(?:[0-9.]+\s+){3}(?:rg|RG)|[0-9.]+\s+[gG])(?=\s|$)'
def round_ends(f):
 from matplotlib.patches import PathPatch
 from matplotlib.path import Path as Curve
 for ax in f.axes:
  for bar in ax.containers:
   if not isinstance(bar,mpl.container.BarContainer):continue
   for rect in bar.patches:
    x,y=rect.get_xy();w=rect.get_width();h=rect.get_height()
    if w<=0 or h<=0:continue
    vert=bar.orientation=='vertical'
    b,t=(w,h) if vert else (h,w)
    dx,dy=abs(ax.transData.transform((1,1))-ax.transData.transform((0,0)))
    if not vert:dx,dy=dy,dx
    r=min(f.dpi*1.45/72,b*dx*.23,t*dy*.45);u=r/dx;v=r/dy
    pts=[(0,0),(b,0),(b,t-v),(b,t),(b-u,t),(u,t),(0,t),(0,t-v),(0,0)]
    coords=[(x+i,y+j) if vert else (x+j,y+i) for i,j in pts]
    ax.add_patch(PathPatch(Curve(coords,[1,2,2,3,3,2,3,3,79]),fc=rect.get_facecolor(),ec='none',zorder=rect.get_zorder()))
    rect.set_visible(False)
def save(f,name):
 round_ends(f)
 for t in f.findobj(mpl.text.Text):t.set_fontsize(10)
 f.savefig('Preview/'+name+'.png',dpi=280)
 buf=io.BytesIO();f.savefig(buf,format='pdf',dpi=600 if name=='Fig8_contacts' else 100);plt.close(f)
 d=fitz.open(stream=buf.getvalue(),filetype='pdf')
 flat(d[0],Path('SVG/'+name+'.svg'))
 for i in d[0].get_contents()+[x[0] for x in d[0].get_xobjects()]:
  a=d.xref_stream(i).decode('latin1');b=re.sub(pattern,lambda m:convert(m.group()),a);d.update_stream(i,b.encode('latin1'))
 ic=d.get_new_xref();d.update_object(ic,'<< /N 4 /Alternate /DeviceCMYK >>');d.update_stream(ic,profile.read_bytes())
 d.xref_set_key(d.pdf_catalog(),'OutputIntents',f'[<< /Type /OutputIntent /S /GTS_PDFX /OutputConditionIdentifier (FOGRA39) /Info (Coated FOGRA39) /DestOutputProfile {ic} 0 R >>]')
 d.save('CMYK/'+name+'.pdf',garbage=4,deflate=True)
def label(ax,letter,title,x=-.18,y=1.09,c=ink):
 ax.text(x,y,letter,transform=ax.transAxes,weight='bold')
 ax.text(0,y,title,transform=ax.transAxes,weight='bold',color=c)
def shades(c,n):
 return [tuple(np.array(mpl.colors.to_rgb(c))*.63) if j==0 else tint(c,.27 if j==1 else .54) for j in range(n)]
def err(ax,x,y,c,horiz=False):
 if len(y)<2:return
 kw=dict(ecolor=shades(c,1)[0],elinewidth=1.05,capsize=3,capthick=1,fmt='none',zorder=5,clip_on=False)
 e=np.std(y,ddof=1)/np.sqrt(len(y))
 if horiz:ax.errorbar(np.mean(y),x,xerr=e,**kw)
 else:ax.errorbar(x,np.mean(y),yerr=e,**kw)
def points(ax,x,y,c,open=False):
 dat=pd.DataFrame(dict(x=x,y=y));summ=dat.groupby('x').y.agg(['mean','sem'])
 for dose,g in dat.groupby('x'):
  for val,col in zip(g.y,shades(c,len(g))):
   ax.plot(dose,max(0,val),'o' if val>=0 else 'v',ms=3 if val>=0 else 4,mew=.45,mfc='white' if open else col,mec=col if open else 'white',clip_on=False,zorder=3)
 ax.plot(summ.index,summ['mean'],'o',ms=3.6,mew=.75,mfc='white' if open else c,mec=c,zorder=4,clip_on=False)
 ax.errorbar(summ.index,summ['mean'],yerr=summ['sem'],fmt='none',elinewidth=1,capsize=2.6,capthick=.95,color=shades(c,1)[0],zorder=5,clip_on=False)
