from style import *
from lxml import etree as E
import colorsys
def recol(c):
 if not c or len(c)!=7 or not c.startswith('#'):return c
 if c in ['#46788e','#447c94','#97b319','#8ca817','#78b7c9','#6badc1','#e58b7b','#e27866','#b8543f','#895782','#c9b870','#c29422']:
  return {'#46788e':cs['PPGG'],'#447c94':cs['PPGG'],'#97b319':cs['Δtail'],'#8ca817':cs['Δtail'],'#78b7c9':cs['ΔZBD'],'#6badc1':cs['ΔZBD'],'#e58b7b':cs['ΔCTT'] if name=='Fig05' else cs['Δcap'],'#e27866':cs['ΔCTT'],'#b8543f':cs['ΔCTT'],'#895782':cs['ΔPrimase'],'#c9b870':cs['ΔPrimase'],'#c29422':cs['ΔPrimase']}[c]
 h,s,v=colorsys.rgb_to_hsv(*mpl.colors.to_rgb(c));h*=360
 if s<.145:return c
 if c.lower() in ['#264957','#294b5a','#2c4a58']:return ink
 if 45<h<110:k='Δtail'
 elif 12<=h<=45:k='Δcap'
 elif h>295:k='ΔPrimase'
 elif h<12:k='ΔCTT'
 elif 175<h<199:k='ΔZBD'
 elif 199<=h<245:k='PPGG'
 else:return c
 if name in ['Fig05','FigS03','FigS05']:
  if h<17:k='ΔCTT'
  if 17<=h<62:k='ΔPrimase'
 rgb=cs[k]
 return mpl.colors.to_hex(tint(rgb,max(0,1-s/.73))) if s<.69 else rgb
fonts=[str(Path('/System/Library/Fonts/Supplemental')/f) for f in ['Arial.ttf','Arial Bold.ttf']]
ft=[fitz.Font(fontfile=k) for k in fonts]
for src in sorted(Path('Legacy').glob('*.svg')):
 name=src.stem.replace('Figure_','Fig')
 root=E.parse(str(src)).getroot()
 l,t,w,h=map(float,root.get('viewBox').split())
 factor=1.32 if name not in ['FigS22','FigS07','FigS11'] else 1.49
 texts=[]
 for item in list(root):
  if name in ['FigS10','FigS11'] and item.get('transform','').startswith(('matrix(1,0,0,-1,64.617','matrix(1,0,0,-1,65.736')) and len(item.get('d',''))>100:
   from fontTools.svgLib.path import parse_path
   from fontTools.pens.recordingPen import RecordingPen
   rec=RecordingPen();parse_path(item.get('d'),rec)
   ds=[]
   for op,pts in rec.value:
    if op not in ['moveTo','lineTo']:continue
    x,y=pts[0]
    if x>390:
     y=ly+(y-ly)*(390-lx)/(x-lx);ds.append('L390 '+str(y));break
    ds.append(('M' if not ds else 'L')+str(x)+' '+str(y));lx,ly=x,y
   if ds:item.set('d',''.join(ds))
  if name=='Fig06' and '220.8121,162.74442' in item.get('transform',''):
   item.set('transform','matrix(1,0,0,-1,220.8121,188.46)');item.set('d','M0 0V-83.946')
  for key in ['fill','stroke']:
   if key in item.attrib:item.set(key,recol(item.get(key)))
  if not item.tag.endswith('text'):continue
  txt=item.text or '';bold=int(item.get('font-weight')=='bold');a,b,c,e,u,v=map(float,item.get('transform')[7:-1].split())
  x=float(item.get('x'));y=float(item.get('y'));fs=float(item.get('font-size'))
  size=ft[bold].text_length(txt,fontsize=fs)
  x=(x+size/2)*factor-ft[bold].text_length(txt,fontsize=10)/2;y=y*factor+(10-fs*factor)*.33
  texts.append((fitz.Point(a*x+c*y+(u-l)*factor,b*x+e*y+(v-t)*factor),txt,bold,90 if b<-.5 else 0,mpl.colors.to_rgb(item.get('fill',ink))))
  root.remove(item)
 root.set('width',str(w*factor));root.set('height',str(h*factor))
 base=fitz.open(stream=E.tostring(root),filetype='svg');d=fitz.open(stream=base.convert_to_pdf(),filetype='pdf')
 pg=d[0];shape=pg.new_shape()
 for pt,txt,bold,rot,col in texts:
  shape.insert_text(pt,txt,fontname='FArial'+str(bold),fontfile=fonts[bold],fontsize=10,rotate=rot,color=col)
 shape.commit();d.subset_fonts()
 flat(pg,Path('SVG/'+name+'.svg'))
 pg.get_pixmap(matrix=fitz.Matrix(2.6,2.6)).save('Preview/'+name+'.png')
 for i in pg.get_contents()+[x[0] for x in pg.get_xobjects()]:
  a=d.xref_stream(i).decode('latin1');b=re.sub(pattern,lambda m:convert(m.group()),a);d.update_stream(i,b.encode('latin1'))
 ic=d.get_new_xref();d.update_object(ic,'<< /N 4 /Alternate /DeviceCMYK >>');d.update_stream(ic,profile.read_bytes())
 d.xref_set_key(d.pdf_catalog(),'OutputIntents',f'[<< /Type /OutputIntent /S /GTS_PDFX /OutputConditionIdentifier (FOGRA39) /Info (Coated FOGRA39) /DestOutputProfile {ic} 0 R >>]')
 d.save('CMYK/'+name+'.pdf',garbage=4,deflate=True)
