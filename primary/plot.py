"""Render the six panels and editable artwork from rankings.csv and networks.csv."""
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
from analysis import read,P
font=Path(os.environ.get('LIBERATION_SANS','/usr/share/fonts/truetype/liberation'))
for k,t in [('R','Regular'),('B','Bold'),('I','BoldItalic')]:fm.registerFont(TTFont(k,str(font/f'LiberationSans-{t}.ttf')))
black='#000000';blue='#006DDB';pale='#B3D3F4'
W=226;gap=10;sc=510/(2*W+gap+10)
def rgb(c):return RGBColor.from_string(c[1:])
def clean(s):
 for el in s._element.xpath('.//a:effectRef'):el.set('idx','0')
 s._element.spPr.append(OxmlElement('a:effectLst'))
def fmt(v):return ('%.2f'%float(v)).replace('-0.00','0.00').replace('-','−')
def panel(p,summary,rows,nmax,limits):
 a=[];sz=6.5
 def txt(x,y,t,f='R',c=black,s=sz,align=0):
  w=fm.stringWidth(t,f,s);x-=align*w;assert x>=0 and x+w<W,(t,x,w)
  a.append(('t',x,y,t,f,c,s,w))
 def ln(x,y,u,v,w=.5):a.append(('l',x,y,u,v,w))
 def rect(x,y,w,h,c,rad=0):a.append(('r',x,y,w,h,c,rad))
 left=67.5;right=152.5;axis=21+7.25*nmax+6.0
 lo,hi,step=limits
 def xx(v):return left+(float(v)-lo)*(right-left)/(hi-lo)
 txt(3,8,p,'B',blue,8.0);txt(14,8,summary['outcome'],'B',blue)
 txt(3,18.7,'Treatment','B');txt(47.4,18.7,'P','I');txt(47.4+fm.stringWidth('P','I',sz),18.7,'-score','B')
 txt(156.3,18.7,summary['measure']+' 95% CI','B')
 ln(.3,21.3,W-.3,21.3);ln(xx(0),21.3,xx(0),axis)
 # Use a common vertical span in both panels, distributing rows evenly.
 span=7.25*(nmax-1)
 pitch=span/(len(rows)-1) if len(rows)>1 else 0
 for j,r in enumerate(rows):
  y=27.6+pitch*j;x=xx(r['effect']);l=xx(r['lower']);u=xx(r['upper'])
  assert left<=l<x<u<=right
  txt(3,y+2.1,r['treatment']);txt(47.4,y+2.1,fmt(r['Pscore']))
  rect(x-2.37,y-2.37,4.74,4.74,blue);ln(l,y,u,y);ln(x,y-.88,x,y+.88)
  txt(156.3,y+2.1,fmt(r['effect'])+' ('+fmt(r['lower'])+' to '+fmt(r['upper'])+')')
 ln(left,axis,right,axis)
 for j in range(round((hi-lo)/step)+1):
  val=lo+j*step;x=xx(val);ln(x,axis,x,axis+2.7);txt(x,axis+10.6,('%g'%val).replace('-','−'),align=.5)
 rect(3,axis+4.3,35.2,17.4,pale,2.4)
 txt(6,axis+11.35,'I²=%.1f%%'%float(summary['I2']));txt(6,axis+19.4,'τ='+fmt(summary['tau']))
 mid=max(103,xx(0));txt(mid-3.1,axis+21.4,'Favours usual care','B',align=1);txt(mid+3.1,axis+21.4,'Favours intervention','B')
 return a,axis+24
def output(path,parts,ww,hh,editable):
 w,h=ww*sc,hh*sc;pdf=Canvas(str(path)+'.pdf',pagesize=(w,h),pageCompression=1,invariant=1)
 pdf.setTitle('Figure 4. Network estimates and P-scores by outcome');pdf.setAuthor('');pdf.scale(sc,sc)
 svg=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}pt" height="{h}pt" viewBox="0 0 {ww} {hh}"><rect width="100%" height="100%" fill="white"/>']
 if editable:
  prs=Presentation();prs.slide_width=Pt(w);prs.slide_height=Pt(h);slide=prs.slides.add_slide(prs.slide_layouts[6]);slide.background.fill.solid();slide.background.fill.fore_color.rgb=rgb('#FFFFFF')
 for label,items,ox,oy in parts:
  svg.append('<g id="Panel_'+label[0]+'">')
  if editable:g=slide.shapes.add_group_shape();g.name=label
  for kind,x,y,*rest in items:
   x+=ox;y+=oy
   if kind=='t':
    t,f,c,sz,tw=rest;pdf.setFillColor(HexColor(c));pdf.setFont(f,sz);pdf.drawString(x,hh-y,t)
    svg.append(f'<text x="{x}" y="{y}" font-size="{sz}" font-style="{"italic" if f=="I" else "normal"}" font-weight="{400 if f=="R" else 700}" font-family="Arial, Liberation Sans, sans-serif" fill="{c}">{escape(t)}</text>')
    if editable:
     s=g.shapes.add_textbox(Pt(x*sc),Pt((y-.899*sz)*sc),Pt((tw+2.4)*sc),Pt(1.2*sz*sc));s.name=t;tf=s.text_frame;tf.clear();tf.word_wrap=False;tf.auto_size=MSO_AUTO_SIZE.NONE;tf.vertical_anchor=MSO_ANCHOR.TOP;tf.margin_top=tf.margin_bottom=tf.margin_left=tf.margin_right=0
     par=tf.paragraphs[0];par.alignment=PP_ALIGN.LEFT;par.space_before=par.space_after=Pt(0);par.line_spacing=Pt(1.14*sz*sc)
     r=par.add_run();r.text=t;r.font.name='Arial';r.font.size=Pt(sz*sc);r.font.bold=f!='R';r.font.italic=f=='I';r.font.color.rgb=rgb(c)
   elif kind=='l':
    u,v,l=rest;u+=ox;v+=oy;pdf.setStrokeColor(HexColor(black));pdf.setLineWidth(l);pdf.line(x,hh-y,u,hh-v)
    svg.append(f'<line x1="{x}" y1="{y}" x2="{u}" y2="{v}" stroke="black" stroke-width="{l}"/>')
    if editable:
     s=g.shapes.add_connector(MSO_CONNECTOR.STRAIGHT,Pt(x*sc),Pt(y*sc),Pt(u*sc),Pt(v*sc));s.line.color.rgb=rgb(black);s.line.width=Pt(l*sc);clean(s)
   else:
    u,v,c,rad=rest;pdf.setFillColor(HexColor(c));pdf.setStrokeColor(HexColor(black));pdf.setLineWidth(.5);pdf.roundRect(x,hh-y-v,u,v,rad,fill=1,stroke=int(bool(rad)))
    svg.append(f'<rect x="{x}" y="{y}" width="{u}" height="{v}" rx="{rad}" fill="{c}" stroke="{"black" if rad else "none"}" stroke-width=".5"/>')
    if editable:
     s=g.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE if rad else MSO_SHAPE.RECTANGLE,Pt(x*sc),Pt(y*sc),Pt(u*sc),Pt(v*sc));s.fill.solid();s.fill.fore_color.rgb=rgb(c);clean(s)
     if rad:s.adjustments[0]=rad/v;s.line.color.rgb=rgb(black);s.line.width=Pt(.5*sc)
     else:s.line.fill.background()
  svg.append('</g>')
 pdf.showPage();pdf.save();svg.append('</svg>');Path(str(path)+'.svg').write_text('\n'.join(svg),encoding='utf8')
 with fitz.open(str(path)+'.pdf') as doc:
  pix=doc[0].get_pixmap(dpi=600,alpha=False);im=Image.frombytes('RGB',(pix.width,pix.height),pix.samples);im.save(str(path)+'.png',dpi=(600,600))
  if editable:
   im.save(str(path)+'.tif',compression='tiff_lzw',dpi=(600,600));doc[0].get_pixmap(matrix=fitz.Matrix(3,3)).save(str(path)+'_preview.png')
 if editable:
  prs.core_properties.title='Figure 4. Network estimates and P-scores by outcome';prs.core_properties.author='';prs.save(str(path)+'.pptx')
def main():
 rr=read('rankings');ss=read('networks');parts=[];top=4
 (P/'panels').mkdir(exist_ok=True)
 for j,p in enumerate('ABCDEF'):
  s=next(t for t in ss if t['panel']==p and t['model']=='all');rows=[r for r in rr if r['panel']==p and r['model']=='all' and r['treatment']!='UC']
  lim=[(-1.5,2,.5),(-1.5,2,.5),(-4,6,2),(-75,100,25),(-15,15,5),(-6,9,3)][j]
  name=p+' '+s['outcome'];part,ht=panel(p,s,rows,[9,7,5][j//2],lim)
  parts.append((name,part,5+(W+gap)*(j%2),top))
  if j%2:top+=ht+9
  piece,ht1=part,ht;output(P/'panels'/(p+'_'+['QoL','PA','MET','6MWD','VO2peak','VO2max'][j]),[(name,piece,4,4)],W+8,ht1+8,False)
 output(P/'Figure4',parts,2*W+gap+10,top-5,True)
def extra():
 rr=read('rankings');ss=read('networks');folder=P/'sensitivity';folder.mkdir(exist_ok=True)
 for mode in ['no_SE_proxy','restricted','no_high']:
  parts=[];y=4;pages='ABCDEF' if mode=='no_high' else 'AB'
  for j,p in enumerate(pages):
   s=next(t for t in ss if t['panel']==p and t['model']==mode)
   rows=[r for r in rr if r['panel']==p and r['model']==mode and r['treatment']!='UC']
   lim=[(-3,4,1),(-1.5,2.5,.5),(-4,8,2),(-75,100,25),(-15,15,5),(-6,9,3)][j]
   a,h=panel(p,s,rows,[9,7,5][j//2],lim)
   parts.append((p,a,5+(W+gap)*(j%2),y))
   if j%2:y+=h+9
  output(folder/mode,parts,2*W+gap+10,y-5,False)
if __name__=='__main__':main();extra()
