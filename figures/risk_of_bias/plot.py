"""Render Figure 3 from the accompanying assessment workbook or counts.csv."""
from pathlib import Path
import os,csv,sys,collections.abc,math,io
from html import escape
import fitz
from PIL import Image
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from pptx import Presentation
from pptx.enum.shapes import MSO_SHAPE,MSO_CONNECTOR
from pptx.enum.text import MSO_ANCHOR,MSO_AUTO_SIZE,PP_ALIGN
from pptx.util import Pt
from pptx.dml.color import RGBColor
from pptx.oxml.xmlchemy import OxmlElement
p=Path(__file__).resolve().parent
out=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else p
out.mkdir(parents=True,exist_ok=True)
font=Path(os.environ.get('LIBERATION_SANS','/usr/share/fonts/truetype/liberation'))
for k,t in [('R','Regular'),('B','Bold')]:fm.registerFont(TTFont(k,str(font/f'LiberationSans-{t}.ttf')))
titles=['Quality of life','Physical activity','Metabolic equivalents','6-minute walk distance','Peak oxygen uptake','Maximal oxygen uptake']
domains=[['Randomization process'],['Deviations from intended','interventions'],['Missing outcome data'],['Measurement of the outcome'],['Selection of the','reported result'],['Overall risk of bias']]
codes=['S','L','H']
def getdata():
 if (out/'Figure3_Revised_RoB2.xlsx').exists():
  import openpyxl as ox
  w=ox.load_workbook(out/'Figure3_Revised_RoB2.xlsx',read_only=True,data_only=True)
  rows=list(w['逐项判定'].values)[4:]
  z=[]
  for a in 'ABCDEF':
   vals=[]
   for r in rows:
    if r[0]!=a:continue
    vals0=list(r[6:11]);assert all(x in codes for x in vals0)
    assert r[11] in ['Y','N']
    v='H' if 'H' in vals0 or ('S' in vals0 and r[11]=='Y') else 'S' if 'S' in vals0 else 'L'
    vals.append(vals0+[v])
   z.append([[col.count(c) for c in codes] for col in zip(*vals)])
  return z
 with (out/'counts.csv').open(encoding='utf-8-sig') as h:rows=list(csv.DictReader(h))
 return [[[int(r[k]) for k in codes] for r in rows if r['panel']==a] for a in 'ABCDEF']
data=getdata()
for a,n in zip(data,[52,22,13,11,6,6]):assert len(a)==6 and all(sum(b)==n for b in a)
with (out/'counts.csv').open('w',encoding='utf-8-sig',newline='') as h:
 wr=csv.writer(h);wr.writerow(['panel','outcome','trials','domain',*codes])
 for i,part in enumerate(data):
  for j,v in enumerate(part):wr.writerow(['ABCDEF'[i],titles[i],sum(v),' '.join(domains[j]),*v])
# The layout is measured in the coordinate system of the supplied two-row reference.
black='#000000';rule='#B6BABA';fill=['#FFFF6D','#23FF23','#910000'];accent=['#B5B535','#14C714','#910000']
def block(i,v,labels):
 a=[]
 def txt(x,y,t,size=28,b=False,align='left'):
  w=fm.stringWidth(t,'B' if b else 'R',size);a.append(('t',x-({'left':0,'mid':.5,'right':1}[align])*w,y,t,size,b,w))
 def ln(x,y,u,v,l=1.4,c=black):a.append(('l',x,y,u,v,l,c))
 def rect(x,y,w,h,c):a.append(('r',x,y,w,h,c))
 if labels:
  txt(36,177,'Domain of bias',28,True);ln(36,195,407,195,1.25,rule)
  ln(36,514,436,514,1.25,rule)
  for j,(lab,y) in enumerate(zip(domains,[238,297.5,357,416.5,476,551.5])):
   for k,t in enumerate(lab):txt(36,y+9+28*(k-(len(lab)-1)/2),t,27.5 if j<5 else 28,j==5)
 txt(378,54,'ABCDEF'[i],40,True);txt(436,54,titles[i],39.5,True)
 txt(436,101,str(sum(v[0]))+' trials',28);txt(1026,101,'Trials, n',28,False,'mid')
 txt(436,177,'Proportion',28,True);txt(930,155,'Some',28,True,'mid');txt(930,181,'concerns',28,True,'mid')
 txt(1035,168,'Low',28,True,'mid');txt(1121,168,'High',28,True,'mid')
 ln(436,195,1168,195,1.25,rule);ln(436,514,1168,514,1.25,rule)
 cols=[930,1035,1121]
 for x,c in zip(cols,accent):rect(x-23,196,46,5.5,c)
 for j,(row,y) in enumerate(zip(v,[238,297.5,357,416.5,476,551.5])):
  x0=436;x=x0;h=31.5;ww=393
  for count,c in zip(row,fill):
   if count==0:continue
   u=ww*count/sum(row);rect(x,y-h/2,u,h,c);x+=u
  x=x0
  for count in row:
   if count and x>x0:ln(x,y-h/2,x,y+h/2,.65,'#656565')
   x+=ww*count/sum(row)
  for xy in [(x0,y-h/2,x0+ww,y-h/2),(x0,y+h/2,x0+ww,y+h/2),(x0,y-h/2,x0,y+h/2),(x0+ww,y-h/2,x0+ww,y+h/2)]:ln(*xy,1.45,black)
  for x,num in zip(cols,row):txt(x,y+9,str(num),28,j==5,'mid')
 ln(436,593,829,593,1.3)
 for j in range(5):
  x=436+393*j/4;ln(x,593,x,602,1.3);txt(x,628,str(25*j)+'%',22,False,'mid')
 return a
parts=[(titles[i],block(i,v,i%2==0),840*(i%2),631*(i//2)) for i,v in enumerate(data)]
def rgb(c):return RGBColor.from_string(c[1:])
def clean(s):
 for el in s._element.xpath('.//a:effectRef'):el.set('idx','0')
 s._element.spPr.append(OxmlElement('a:effectLst'))
def output(path,parts,W,H,main):
 sc=.25;w,h=W*sc,H*sc
 pdf=Canvas(str(path)+'.pdf',pagesize=(w,h),pageCompression=1,invariant=1)
 pdf.setTitle('Risk of bias by outcome');pdf.setAuthor('');pdf.scale(sc,sc)
 svg=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}pt" height="{h}pt" viewBox="0 0 {W} {H}"><rect width="100%" height="100%" fill="white"/>']
 if main:
  prs=Presentation();prs.slide_width=Pt(w);prs.slide_height=Pt(h);slide=prs.slides.add_slide(prs.slide_layouts[6]);slide.background.fill.solid();slide.background.fill.fore_color.rgb=rgb('#FFFFFF')
 for title,items,ox,oy in parts:
  svg.append('<g id="'+title.replace(' ','-')+'">')
  if main:g=slide.shapes.add_group_shape();g.name=title
  for kind,x,y,*rest in items:
   x+=ox;y+=oy
   if kind=='t':
    t,sz,b,tw=rest;assert x>=0 and x+tw<W and y+6<H,(x,y,t,tw)
    pdf.setFillColor(HexColor(black));pdf.setFont('B' if b else 'R',sz);pdf.drawString(x,H-y,t)
    svg.append(f'<text x="{x}" y="{y}" font-size="{sz}" font-weight="{700 if b else 400}" font-family="Arial, Liberation Sans, sans-serif" fill="#000000">{escape(t)}</text>')
    if main:
     s=g.shapes.add_textbox(Pt((x-4)*sc),Pt((y-.898*sz)*sc),Pt((tw+8)*sc),Pt(1.17*sz*sc));s.name=t;tf=s.text_frame;tf.clear();tf.word_wrap=False;tf.auto_size=MSO_AUTO_SIZE.NONE;tf.vertical_anchor=MSO_ANCHOR.TOP;tf.margin_top=tf.margin_bottom=tf.margin_left=tf.margin_right=0
     par=tf.paragraphs[0];par.alignment=PP_ALIGN.CENTER;par.space_before=par.space_after=Pt(0);par.line_spacing=Pt(1.14*sz*sc)
     r=par.add_run();r.text=t;r.font.name='Arial';r.font.size=Pt(sz*sc);r.font.bold=b;r.font.color.rgb=rgb(black)
   elif kind=='l':
    u,v,l,c=rest;u+=ox;v+=oy;pdf.setStrokeColor(HexColor(c));pdf.setLineWidth(l);pdf.line(x,H-y,u,H-v)
    svg.append(f'<line x1="{x}" y1="{y}" x2="{u}" y2="{v}" stroke="{c}" stroke-width="{l}"/>')
    if main:
     s=g.shapes.add_connector(MSO_CONNECTOR.STRAIGHT,Pt(x*sc),Pt(y*sc),Pt(u*sc),Pt(v*sc));s.line.color.rgb=rgb(c);s.line.width=Pt(l*sc);clean(s)
   else:
    u,v,c=rest;pdf.setFillColor(HexColor(c));pdf.rect(x,H-y-v,u,v,fill=1,stroke=0)
    svg.append(f'<rect x="{x}" y="{y}" width="{u}" height="{v}" fill="{c}"/>')
    if main:
     s=g.shapes.add_shape(MSO_SHAPE.RECTANGLE,Pt(x*sc),Pt(y*sc),Pt(u*sc),Pt(v*sc));s.fill.solid();s.fill.fore_color.rgb=rgb(c);s.line.fill.background();clean(s)
  svg.append('</g>')
 pdf.showPage();pdf.save();svg.append('</svg>');Path(str(path)+'.svg').write_text('\n'.join(svg),encoding='utf8')
 with fitz.open(str(path)+'.pdf') as d:
  pix=d[0].get_pixmap(dpi=600,alpha=False);im=Image.frombytes('RGB',(pix.width,pix.height),pix.samples);im.save(str(path)+'.png',dpi=(600,600))
  if main:
   im.save(str(path)+'.tif',compression='tiff_lzw',dpi=(600,600));d[0].get_pixmap(matrix=fitz.Matrix(3,3)).save(str(out/'Figure3_Revised_preview.png'))
 if main:
  prs.core_properties.title='Risk of bias by outcome';prs.core_properties.author='';prs.save(str(path)+'.pptx')
output(out/'Figure3_Revised',parts,2048,1914,True)
(out/'panels').mkdir(exist_ok=True)
for i,v in enumerate(data):output(out/'panels'/('ABCDEF'[i]+'_'+['QoL','PA','MET','6MWD','VO2peak','VO2max'][i]),[(titles[i],block(i,v,True),0,0)],1206,652,False)
