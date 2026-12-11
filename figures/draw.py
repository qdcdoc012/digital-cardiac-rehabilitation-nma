"""Rebuild from figure.json. Python 3 with reportlab, PyMuPDF, Pillow, python-pptx and Liberation Sans."""
import json,math,os,io,sys,collections.abc,itertools
from pathlib import Path
from html import escape
import fitz
from PIL import Image
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from pptx import Presentation
from pptx.enum.shapes import MSO_SHAPE,MSO_CONNECTOR
from pptx.enum.text import MSO_ANCHOR,MSO_AUTO_SIZE,PP_ALIGN
from pptx.util import Pt
from pptx.dml.color import RGBColor
from pptx.oxml.xmlchemy import OxmlElement
base=Path(__file__).resolve().parent
data=json.loads((base/'figure.json').read_text(encoding='utf8'))
out=base.parent/'art';out.mkdir(exist_ok=True)
font=Path(os.environ.get('LIBERATION_SANS','/usr/share/fonts/truetype/liberation'))
for key,s in [('R','Regular'),('I','Italic'),('B','Bold'),('BI','BoldItalic')]:fm.registerFont(TTFont(key,str(font/f'LiberationSans-{s}.ttf')))
W=254;H=232;ink='#000000';blue='#006DDB';purple='#480092'
orders=['UC VC VR+UC SMS+UC WEB SMT WRM+UC SMT+UC APP+UC WRM', 'UC VC WEB+UC WEB SMS+UC SMT WRM+UC SMT+UC APP+UC APP', 'UC APP+UC SMT+UC SMS+UC SMT VC WRM+UC WRM', 'UC APP+UC SMT WRM SMT+UC WRM+UC', 'UC VC SMT SMT+UC WRM WRM+UC', 'UC WRM SMT+UC APP+UC WRM+UC']
# Positions are measured in printer's points. Text origins refer to the baseline.
def width(ss,sz):return sum(fm.stringWidth(t,f,sz) for t,f in ss)
def segdist(x,y,seg):
 (a,b),(c,d),w=seg[:3];dx=c-a;dy=d-b;t=max(0,min(1,((x-a)*dx+(y-b)*dy)/(dx*dx+dy*dy)))
 return math.hypot(x-a-t*dx,y-b-t*dy)-w/2
def rectdist(a,b):return math.hypot(max(0,a[0]-b[2],b[0]-a[2]),max(0,a[1]-b[3],b[1]-a[3]))
def rpoints(r):
 x,y,u,v=r
 return [(x+(u-x)*t/10,h) for t in range(11) for h in (y,v)]+[(h,y+(v-y)*t/10) for t in range(11) for h in (x,u)]
def panel(i,d):
 items=[];boxes=[]
 def label(x,y,ss,sz,col=ink,align='left'):
  w=width(ss,sz);x-=w*{'left':0,'mid':.5,'right':1}[align]
  items.append(('t',x,y,ss,sz,col));boxes.append((x,y-.75*sz,x+w,y+.2*sz))
 n=d['nodes'];keys=orders[i].split();assert set(keys)==set(n)
 r={k:10.25*math.sqrt(b[0]/max(a[0] for a in n.values())) for k,b in n.items()}
 ang={k:math.radians(30+360*j/len(keys)) for j,k in enumerate(keys)}
 pos={k:(W/2+72.5*math.cos(t),H/2+8-72.5*math.sin(t)) for k,t in ang.items()}
 ed=[]
 for a,b,num in d['edges']:
  if a=='UC':a,b=b,a
  if b!='UC' and pos[a][0]>pos[b][0]:a,b=b,a
  w=1.46*math.sqrt(num)+.075*(num-1)
  seg=(pos[a],pos[b],w,num,a,b);ed.append(seg);items.append(('l',pos[a],pos[b],w))
 for k in keys:items.append(('c',*pos[k],r[k]))
 title=d['title']
 label(W/2,14,[(title+' (','B'),('N','BI'),('='+str(d['N'])+')','B')],9.3,blue,'mid')
 for k,(x,y) in pos.items():
  dx=math.cos(ang[k]);dy=-math.sin(ang[k]);q=r[k];sz=8.5
  if k=='UC':xx=x+q+3;yy=y-3.1;align='left'
  elif dy<-.81:xx=x;yy=y-q-14.0;align='mid'
  elif dy>.81:xx=x;yy=y+q+9.4;align='mid'
  else:
   xx=x+math.copysign(q+3.4,dx);yy=y-2.1+dy*7.9;align='left' if dx>0 else 'right'
  label(xx,yy,[(k,'R')],sz,align=align)
  label(xx,yy+10.0,[('(','R'),('n','I'),(n[k][1]+')','R')],sz,align=align)
 for seg in sorted(ed,key=lambda s:-s[3]):
  (x,y),(u,v),w,num,a,b=seg
  dx=u-x;dy=v-y;L=math.hypot(dx,dy);tx=dx/L;ty=dy/L
  nx=-ty;ny=tx
  if (abs(ny)>.38 and ny>0) or (abs(ny)<=.38 and nx<0):nx=-nx;ny=-ny
  ss=[(str(num),'B')];sz=8.5;ww=width(ss,sz);hh=6.3
  cand=[]
  for t in (.5,.45,.55,.4,.6,.35,.65,.3,.7,.25,.75):
   for side in (1,-1):
    for pad in (1.65,2.45,3.25):
     off=w/2+abs(nx)*ww/2+abs(ny)*hh/2+pad
     xx=x+t*dx+nx*side*off;yy=y+t*dy+ny*side*off
     rect=(xx-ww/2,yy-hh/2,xx+ww/2,yy+hh/2)
     clear=min([rectdist(rect,q) for q in boxes]+[rectdist(rect,(z[0]-r[k],z[1]-r[k],z[0]+r[k],z[1]+r[k])) for k,z in pos.items()]+[min(segdist(px,py,e) for px,py in rpoints(rect)) for e in ed if e!=seg])
     score=14*abs(t-.5)+(.6 if side<0 else 0)+.8*(pad-1.65)+max(0,6-clear)*1.8+max(0,2.6-clear)*40
     cand.append((score,xx,yy))
  _,xx,yy=min(cand)
  # Keep the crossing in the first panel clear and label each edge on its own side.
  if i==0 and (a,b)==('SMT+UC','WRM'):xx=x+dx*.835+4;yy=y+dy*.835+3.7
  if i==0 and (a,b)==('APP+UC','UC'):xx=x+dx*.435-6.5;yy=y+dy*.435
  label(xx,yy+3.0,ss,sz,align='mid')
 for j,b in enumerate(boxes):
  assert b[0]>1 and b[2]<W-1 and b[1]>1 and b[3]<H-1,(i,b)
  for c in boxes[:j]:
   if rectdist(b,c)==0:print('Touching text boxes',i,b,c)
 return items
panels=[panel(i,d) for i,d in enumerate(data)]
def svgline(x,y,ss,sz,c):
 txt=''
 for t,f in ss:txt+=f'<tspan font-style="{"italic" if "I" in f else "normal"}" font-weight="{"bold" if "B" in f else "normal"}">{escape(t)}</tspan>'
 return f'<text x="{x:.4f}" y="{y:.4f}" font-family="Arial, Liberation Sans, sans-serif" font-size="{sz}" fill="{c}">{txt}</text>'
def output(path,w,h,parts,dpi,main=False):
 pdf=Canvas(str(path)+'.pdf',pagesize=(w,h),pageCompression=1,invariant=1)
 pdf.setTitle('Evidence networks for six cardiac rehabilitation outcomes' if main else parts[0][0]);pdf.setAuthor('')
 svg=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}pt" height="{h}pt" viewBox="0 0 {w} {h}"><rect width="100%" height="100%" fill="white"/>']
 for title,items,ox,oy in parts:
  svg.append(f'<g id="{title}" transform="translate({ox},{oy})">')
  pdf.saveState();pdf.translate(ox,-oy)
  for kind,*args in items:
   if kind=='l':
    (x,y),(u,v),lw=args;pdf.setLineWidth(lw);pdf.setStrokeColor(HexColor(ink));pdf.line(x,h-y,u,h-v)
    svg.append(f'<line x1="{x}" y1="{y}" x2="{u}" y2="{v}" stroke="black" stroke-width="{lw}"/>')
   if kind=='c':
    x,y,r=args;pdf.setFillColor(HexColor(purple));pdf.setStrokeColor(HexColor(blue));pdf.setLineWidth(.23);pdf.circle(x,h-y,r,stroke=0,fill=1)
    svg.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{purple}" stroke="none"/>')
   if kind=='t':
    x,y,ss,sz,col=args;svg.append(svgline(*args));pdf.setFillColor(HexColor(col))
    for t,f in ss:
     pdf.setFont(f,sz);pdf.drawString(x,h-y,t);x+=fm.stringWidth(t,f,sz)
  pdf.restoreState();svg.append('</g>')
 pdf.showPage();pdf.save();svg.append('</svg>');Path(str(path)+'.svg').write_text('\n'.join(svg),encoding='utf8')
 with fitz.open(str(path)+'.pdf') as doc:
  pix=doc[0].get_pixmap(dpi=dpi,alpha=False);im=Image.frombytes('RGB',(pix.width,pix.height),pix.samples)
  im.save(str(path)+'.png',dpi=(dpi,dpi))
  if main:
   im.save(str(path)+'.tif',dpi=(dpi,dpi),compression='tiff_lzw')
   doc[0].get_pixmap(matrix=fitz.Matrix(2.5,2.5)).save(str(out/'preview.png'))
def rgb(c):return RGBColor.from_string(c[1:])
def clean(shape):
 for el in shape._element.xpath(".//a:effectRef"):el.set("idx","0")
 sp=shape._element.spPr
 for t in list(sp):
  if t.tag.endswith('effectLst'):sp.remove(t)
 sp.append(OxmlElement('a:effectLst'))
def ppt(parts,w,h):
 prs=Presentation();prs.slide_width=Pt(w);prs.slide_height=Pt(h);slide=prs.slides.add_slide(prs.slide_layouts[6]);slide.background.fill.solid();slide.background.fill.fore_color.rgb=rgb('#FFFFFF')
 for title,items,ox,oy in parts:
  g=slide.shapes.add_group_shape();g.name=title
  for kind,*args in items:
   if kind=='l':
    (x,y),(u,v),lw=args;s=g.shapes.add_connector(MSO_CONNECTOR.STRAIGHT,Pt(x+ox),Pt(y+oy),Pt(u+ox),Pt(v+oy));s.line.color.rgb=rgb(ink);s.line.width=Pt(lw);clean(s)
   elif kind=='c':
    x,y,r=args;s=g.shapes.add_shape(MSO_SHAPE.OVAL,Pt(x+ox-r),Pt(y+oy-r),Pt(2*r),Pt(2*r));s.fill.solid();s.fill.fore_color.rgb=rgb(purple);s.line.fill.background();clean(s)
   else:
    x,y,ss,sz,col=args;ww=width(ss,sz);s=g.shapes.add_textbox(Pt(x+ox-1.3),Pt(y+oy-.91*sz),Pt(ww+2.6),Pt(1.22*sz));s.name=''.join(t for t,f in ss);tf=s.text_frame;tf.clear();tf.word_wrap=False;tf.auto_size=MSO_AUTO_SIZE.NONE;tf.vertical_anchor=MSO_ANCHOR.TOP
    tf.margin_top=tf.margin_bottom=tf.margin_left=tf.margin_right=0
    par=tf.paragraphs[0];par.alignment=PP_ALIGN.CENTER;par.space_before=par.space_after=Pt(0);par.line_spacing=Pt(1.14*sz)
    for t,f in ss:
     run=par.add_run();run.text=t;ft=run.font;ft.name='Arial';ft.size=Pt(sz);ft.bold='B' in f;ft.italic='I' in f;ft.color.rgb=rgb(col)
 prs.core_properties.title='Evidence networks for six cardiac rehabilitation outcomes';prs.core_properties.author='';prs.save(out/'Figure2_Revised.pptx')
parts=[(d['key'],panels[i],W*(i%2),H*(i//2)+4) for i,d in enumerate(data)]
quick='--preview' in sys.argv
output(out/'Figure2_Revised',2*W,3*H+8,parts,120 if quick else 600,True)
ppt(parts,2*W,3*H+8)
if not quick:
 (out/'panels').mkdir(exist_ok=True)
 for i,(k,items,_,_) in enumerate(parts):output(out/'panels'/f'{i+1:02}_{k}',W,H,[(k,items,0,0)],600)
