"""Draw the six-outcome rank-heat plot from unrounded Figure 4 P-scores."""
from pathlib import Path
import collections.abc, math, os, csv, io
from html import escape
from lxml import etree as et
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.enums import TA_JUSTIFY
from reportlab.platypus import Paragraph
import fitz
from PIL import Image
from pptx import Presentation
from pptx.enum.shapes import MSO_SHAPE, MSO_CONNECTOR
from pptx.enum.text import MSO_ANCHOR,MSO_AUTO_SIZE,PP_ALIGN
from pptx.util import Pt
from pptx.dml.color import RGBColor
from pptx.oxml.xmlchemy import OxmlElement
from pptx.oxml.ns import qn
P=Path(__file__).resolve().parent
fonts=Path(os.getenv('LIBERATION_FONTS','/usr/share/fonts/truetype/liberation'))
for a,b in [('R','Sans-Regular'),('S','Serif-Regular'),('SB','Serif-Bold')]:fm.registerFont(TTFont(a,str(fonts/('Liberation'+b+'.ttf'))))
fm.registerFontFamily('S',normal='S',bold='SB')
with (P/'Figure5_scores.csv').open(encoding='utf-8-sig') as h:data=list(csv.DictReader(h))
L=['QoL','PA','MET','6MWD','VO₂peak','VO₂max']
K='ABCDEF'
s={(r['panel'],r['treatment']):float(r['Pscore']) for r in data}
assert len(s)==len(data)==45 and all(0<=z<=1 for z in s.values())
for k,n in zip(K,[10,10,8,6,6,5]):
 scores=[v for (a,b),v in s.items() if a==k];assert len(scores)==n and abs(sum(scores)-n/2)<1e-10
nodes=sorted({j for i,j in s}-{'UC'},key=lambda j:(-s.get(('A',j),-1),-s.get(('B',j),-1),j))+['UC']
assert len(nodes)==12
def integer(v):return str(math.floor(100*v+.5)) if v is not None else ''
with (P/'Figure5_matrix.csv').open('w',encoding='utf-8-sig',newline='') as h:
 q=csv.writer(h);q.writerow(['Treatment']+L)
 for n in nodes:q.writerow([n]+[integer(s.get((k,n))) for k in K])
# ColorBrewer RdYlGn. Interpolate on the unrounded score.
stops='A50026 D73027 F46D43 FDAE61 FEE08B FFFFBF D9EF8B A6D96A 66BD63 1A9850 006837'.split()
def colour(v):
 if v is None:return '#FFFFFF'
 x=10*v;i=min(9,int(x));u=x-i
 return '#'+''.join('%02X'%round((1-u)*int(stops[i][j:j+2],16)+u*int(stops[i+1][j:j+2],16)) for j in (0,2,4))
W,H=406,453;cx,cy=203,203;R=182.;inner=71.;dr=(R-inner)/6
scale=(178*72/25.4)/W
pitch=360/(len(nodes)+1);half=(pitch-1.94)/2
def point(t,r):
 a=math.radians(t);return cx+r*math.sin(a),cy-r*math.cos(a)
def arc(t,u,r):
 a,b=map(math.radians,(t,u));v=r*4*math.tan((b-a)/4)/3;x,y=point(t,r);xx,yy=point(u,r)
 return (x+v*math.cos(a),y+v*math.sin(a),xx-v*math.cos(b),yy-v*math.sin(b),xx,yy)
def sector(t,r1,r2):
 a=t-half;b=t+half
 return [('M',*point(a,r2)),('C',*arc(a,t,r2)),('C',*arc(t,b,r2)),('L',*point(b,r1)),('C',*arc(b,t,r1)),('C',*arc(t,a,r1)),('Z',)]
def el(tag,**kwargs):
 z=OxmlElement('a:'+tag)
 for k,v in kwargs.items():z.set(k,str(v))
 return z
def clean(shape):
 for z in shape._element.xpath('.//a:effectRef'):z.set('idx','0')
 shape._element.spPr.append(el('effectLst'))
def rgb(c):return RGBColor.from_string(c.strip('#'))
def pt(x):return Pt(x*scale)
def txsize(t,f):return fm.stringWidth(t,'R',f)
def rot(t):return ((t+90)%180)-90
doc=Canvas(str(P/'Figure5.pdf'),pagesize=(W*scale,H*scale),invariant=1,pageCompression=1)
doc.setTitle('Figure 5. Treatment rankings across six outcomes');doc.setAuthor('');doc.scale(scale,scale)
svg=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W*scale:.4f}pt" height="{H*scale:.4f}pt" viewBox="0 0 {W} {H}">','<title>Figure 5. Treatment rankings across six outcomes</title>','<desc>From the outside inward, the rings show quality of life, physical activity, metabolic equivalents, six-minute walk distance, peak oxygen uptake, and maximal oxygen uptake. White cells have no network estimate.</desc>','<rect width="100%" height="100%" fill="white"/>']
prs=Presentation();prs.slide_width=pt(W);prs.slide_height=pt(H);slide=prs.slides.add_slide(prs.slide_layouts[6]);slide.background.fill.solid();slide.background.fill.fore_color.rgb=rgb('#FFFFFF')
prs.core_properties.title='Figure 5. Treatment rankings across six outcomes';prs.core_properties.author=''
def group(name):
 g=slide.shapes.add_group_shape();g.name=name;svg.append('<g id="'+name.replace('+','_plus_').replace(' ','_')+'">');return g
def shape(g,cmd,c,label):
 d=doc.beginPath()
 for typ,*v in cmd:
  q=[(H-x if i%2 else x) for i,x in enumerate(v)]
  {'M':d.moveTo,'L':d.lineTo,'C':d.curveTo,'Z':d.close}[typ](*q)
 doc.setStrokeColor(HexColor('#000000'));doc.setLineWidth(.5);doc.setFillColor(HexColor(c));doc.drawPath(d,stroke=1,fill=1)
 path=' '.join(cmd[0]+' '+' '.join('%.6f'%x for x in cmd[1:]) for cmd in cmd)
 svg.append(f'<path d="{path}" fill="{c}" stroke="#000" stroke-width=".5"><title>{escape(label)}</title></path>')
 xs=[x for z in cmd for x in z[1::2]];ys=[y for z in cmd for y in z[2::2]];x0=min(xs);y0=min(ys);w=max(xs)-x0;h=max(ys)-y0
 sh=g.shapes.add_shape(MSO_SHAPE.RECTANGLE,pt(x0),pt(y0),pt(w),pt(h));sh.name=label;pr=sh._element.spPr;old=pr.find(qn('a:prstGeom'));geom=el('custGeom')
 for a in ['avLst','gdLst','ahLst','cxnLst']:geom.append(el(a))
 geom.append(el('rect',l='l',t='t',r='r',b='b'));pl=el('pathLst');geom.append(pl);pa=el('path',w=round(w*10000),h=round(h*10000));pl.append(pa)
 for typ,*v in cmd:
  z=el(dict(M='moveTo',L='lnTo',C='cubicBezTo',Z='close')[typ])
  for i in range(0,len(v),2):z.append(el('pt',x=round((v[i]-x0)*10000),y=round((v[i+1]-y0)*10000)))
  pa.append(z)
 pr.replace(old,geom);sh.fill.solid();sh.fill.fore_color.rgb=rgb(c);sh.line.width=pt(.5);sh.line.color.rgb=rgb('#000000');clean(sh)
def text(g,x,y,t,angle=0,fs=9.2):
 # The common anchor is the optical centre of the line.
 w=txsize(t,fs);dy=fs*.343
 doc.saveState();doc.translate(x,H-y);doc.rotate(-angle);doc.setFont('R',fs);doc.setFillColor(HexColor('#000000'));doc.drawString(-w/2,-dy,t);doc.restoreState()
 svg.append(f'<text transform="translate({x:.6f} {y:.6f}) rotate({angle:.6f})" x="0" y="{dy:.6f}" text-anchor="middle" font-family="Arial, Liberation Sans, sans-serif" font-size="{fs}" fill="black">{escape(t)}</text>')
 sh=g.shapes.add_textbox(pt(x-(w+2)/2),pt(y-fs*.555),pt(w+2),pt(fs*1.11));sh.name=t;sh.rotation=angle%360;tf=sh.text_frame;tf.clear();tf.word_wrap=False;tf.auto_size=MSO_AUTO_SIZE.NONE;tf.vertical_anchor=MSO_ANCHOR.TOP
 tf.margin_top=tf.margin_bottom=tf.margin_left=tf.margin_right=0
 par=tf.paragraphs[0];par.alignment=PP_ALIGN.CENTER;par.space_before=par.space_after=Pt(0);par.line_spacing=pt(fs*1.14)
 rr=par.add_run();rr.text=t;rr.font.name='Arial';rr.font.size=pt(fs);rr.font.color.rgb=rgb('#000000')
def curved(g,t,r,word,fs):
 sign=1 if math.cos(math.radians(t))>=0 else -1
 radius=r+sign*fs*.343
 widths=[txsize(ch,fs) for ch in word];offset=-sum(widths)/2
 for ch,w in zip(word,widths):
  phi=t+sign*math.degrees((offset+w/2)/radius)
  text(g,*point(phi,r),ch,rot(phi),fs);offset+=w
for j,node in enumerate(['Outcome']+nodes):
 t=j*pitch;g=group(node)
 for h,(k,lab) in enumerate(zip(K,L)):
  r2=R-h*dr;r1=r2-dr;mid=(r1+r2)/2
  v=s.get((k,node));val=integer(v) if j else lab
  shape(g,sector(t,r1,r2),colour(v),node+' / '+lab+' / '+(val or 'No estimate'))
  if val:
   font=9.2 if j or h<4 else 8.4
   assert txsize(val,font)+2.2<2*(mid-font*.42)*math.tan(math.radians(half)),(node,val)
   text(g,*point(t,mid),val,rot(t),font)
 curved(g,t,R+6.6,node,9.2);svg.append('</g>')
# Horizontal colour key. White dashed tick marks match the source figure.
g=group('Colour scale');x0=119.;barw=168.;by=421.;bh=9.2
text(g,cx,411.6,'P-score (×100)',0,9.2)
cols=[HexColor('#'+x) for x in stops]
doc.saveState();path=doc.beginPath();path.rect(x0,H-by-bh,barw,bh);doc.clipPath(path,stroke=0,fill=0);doc.linearGradient(x0,0,x0+barw,0,cols,extend=True);doc.restoreState()
svg.append('<defs><linearGradient id="rank_colour">'+''.join(f'<stop offset="{i*10}%" stop-color="#{c}"/>' for i,c in enumerate(stops))+'</linearGradient></defs>')
svg.append(f'<rect x="{x0}" y="{by}" width="{barw}" height="{bh}" fill="url(#rank_colour)"/>')
sh=g.shapes.add_shape(MSO_SHAPE.RECTANGLE,pt(x0),pt(by),pt(barw),pt(bh));sh.name='P-score colour scale';sh.line.fill.background();sh.fill.solid();pr=sh._element.spPr;old=pr.find(qn('a:solidFill'));grad=el('gradFill',rotWithShape='1');gl=el('gsLst')
for i,c in enumerate(stops):
 gs=el('gs',pos=i*10000);gs.append(el('srgbClr',val=c));gl.append(gs)
grad.append(gl);grad.append(el('lin',ang=0,scaled=0));pr.replace(old,grad);clean(sh)
for v in range(0,101,20):
 x=x0+barw*v/100;text(g,x,by+bh+8.0,str(v),0,9.2)
 if v in [0,100]:continue
 for u,b in [(0,3.25),(5.95,bh)]:
  doc.setStrokeColor(HexColor('#FFFFFF'));doc.setLineWidth(.55);doc.line(x,H-by-u,x,H-by-b)
  svg.append(f'<line x1="{x}" y1="{by+u}" x2="{x}" y2="{by+b}" stroke="white" stroke-width=".55"/>')
  line=g.shapes.add_connector(MSO_CONNECTOR.STRAIGHT,pt(x),pt(by+u),pt(x),pt(by+b));line.line.width=pt(.55);line.line.color.rgb=rgb('#FFFFFF');clean(line)
svg.extend(['</g>','</svg>']);(P/'Figure5.svg').write_text('\n'.join(svg),encoding='utf8')
doc.showPage();doc.save();prs.save(P/'Figure5.pptx')
cap="""Fig 5. Treatment rankings across six outcomes. Each sector represents a treatment. From the outermost ring inwards, the outcomes are quality of life (QoL), physical activity (PA), metabolic equivalents (MET), 6-minute walk distance (6MWD), peak oxygen uptake (VO₂peak), and maximal oxygen uptake (VO₂max). Values are P-scores multiplied by 100 and rounded to the nearest integer. Colours reflect unrounded scores. Green indicates a higher ranking and red a lower ranking within each outcome network. White cells indicate that the treatment was absent from that network. APP, mobile application. SMS, text messaging. SMT, social media or telephone coaching. UC, usual care. VC, live videoconferencing. VR, virtual or augmented reality. WEB, web-based platform. WRM, wearable devices or remote physiological monitoring. The suffix +UC indicates an intervention added to usual care."""
(P/'Figure5_caption.txt').write_text(cap+'\n',encoding='utf-8')
with fitz.open(P/'Figure5.pdf') as pdf:
 page=pdf[0];pix=page.get_pixmap(dpi=600,alpha=False);im=Image.frombytes('RGB',(pix.width,pix.height),pix.samples)
 im.save(P/'Figure5.png',dpi=(600,600));im.save(P/'Figure5.tif',dpi=(600,600),compression='tiff_lzw')
 page.get_pixmap(matrix=fitz.Matrix(2.45,2.45)).save(P/'Figure5_preview.png')
 w=page.rect.width;h=page.rect.height
 legend=Paragraph(cap.replace('Fig 5.','<font color="#398128"><b>Fig 5.</b></font>').replace('₂','<sub>2</sub>'),ParagraphStyle('caption',fontName='S',fontSize=8.5,leading=11.1,alignment=TA_JUSTIFY))
 _,lh=legend.wrap(w,500);height=h+lh+29;buf=io.BytesIO();c=Canvas(buf,pagesize=(w+18,height),invariant=1)
 c.setFillColor(HexColor('#D4DCF0'));c.rect(0,0,w+18,height,fill=1,stroke=0)
 c.setFillColor(HexColor('#FFFFFF'));c.rect(9,height-h-9,w,h,fill=1,stroke=0);legend.drawOn(c,9,10);c.save()
 framed=fitz.open(stream=buf.getvalue(),filetype='pdf');framed[0].show_pdf_page(fitz.Rect(9,9,w+9,9+h),pdf,0);framed.set_metadata({'title':'Figure 5. Treatment rankings across six outcomes'});framed.save(P/'Figure5_BJA.pdf',garbage=4,deflate=True)
