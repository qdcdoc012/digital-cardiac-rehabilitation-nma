from pathlib import Path
import os,math,itertools,random
os.chdir(Path(__file__).resolve().parent)
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt,matplotlib.patheffects as pe
from matplotlib.ticker import MaxNLocator
import numpy as np,pandas as pd
from collections import Counter
mpl.rcParams.update({'font.family':'Liberation Sans','font.size':9,'pdf.fonttype':42})
P=Path('fig');P.mkdir(exist_ok=True)
s=pd.read_csv('models.csv');a=pd.read_csv('estimates.csv');c=pd.read_csv('counts.csv');arms=pd.read_csv('coding.csv')
outcomes=dict(zip('ABCDEF',['Quality of life','Physical activity','Metabolic equivalents','6-minute walk distance','Peak oxygen uptake','Maximal oxygen uptake']))
ch=dict(zip('ABCDEF',c.iloc[:,0].unique()))
def fmt(x):return f'{x:.2f}'.replace('-0.00','0.00').replace('-','−')
def forest(p,m):
 t=a[(a.panel==p)&(a.model==m)&(a.treatment!='UC')];n=len(t)
 fig=plt.figure(figsize=(6.42,1.04+n*.204));ax=fig.add_axes([0,0,1,1]);ax.set_xlim(0,1);ax.set_ylim(-2.35,n+1.74);ax.axis('off')
 lo,hi=min(0,t.lower.min()),max(0,t.upper.max());ticks=MaxNLocator(nbins=5,steps=[1,2,2.5,5,10]).tick_values(lo,hi)
 L,R=.36,.704;X=lambda x:L+(R-L)*(x-ticks[0])/(ticks[-1]-ticks[0])
 def txt(x,y,z,b=False,h='center',sz=9):ax.text(x,y,z,ha=h,va='center',fontsize=sz,fontweight='bold' if b else 'normal')
 for x,k,h in [(.004,'Treatment','left'),(.18,'Direct\ntrials','center'),(.287,'P-score','center'),((L+R)/2,'Interventions vs. usual care\n('+outcomes[p]+')','center'),(.771,'SMD' if p in 'AB' else 'MD','center'),(.918,'95% CI','center')]:txt(x,n+.72,k,True,h)
 ax.plot([X(0)]*2,[-.50,n-.43],c='black',lw=.8);ax.plot([L,R],[-.50]*2,c='black',lw=.8)
 for x in ticks:
  ax.plot([X(x)]*2,[-.50,-.79],c='k',lw=.7);txt(X(x),-1.18,f'{x:g}'.replace('-','−'),sz=8)
 txt(L,-2.04,'Favours usual care',sz=8.6);txt(R,-2.04,'Favours intervention',sz=8.6)
 for y,(_,r) in zip(reversed(range(n)),t.iterrows()):
  txt(.004,y,r.treatment,h='left');txt(.18,y,str(int(r.direct_UC)));txt(.287,y,fmt(r.Pscore));txt(.771,y,fmt(r.effect));txt(.916,y,'('+fmt(r.lower)+' to '+fmt(r.upper)+')',sz=8.5)
  ax.plot(X(r.effect),y,'s',mfc='#0000ff',mec='#bdbdbd',mew=.8,ms=9,zorder=2);ax.plot([X(r.lower),X(r.upper)],[y,y],c='k',lw=.82,zorder=3);ax.plot([X(r.effect)]*2,[y-.12,y+.12],c='k',lw=.8,zorder=3)
 fig.savefig(P/f'{p}_{m}.png',dpi=450);plt.close(fig)
def net(p):
 data=c[c.iloc[:,0]==ch[p]].copy();data.columns=['out','trial','study','node','n','note','line','doi']
 data=data.merge(arms[['trial','node','split']],on=['trial','node'],validate='one_to_one')
 edge=Counter()
 for k,f in data.groupby('trial'):edge.update(itertools.combinations(sorted(f['split']),2))
 sizes=data.groupby('split').n.sum().to_dict()
 # Rotate the UC node to the right. Reduce avoidable crossings and keep direct links short.
 others=sorted(set(sizes)-{'UC'});n=len(sizes);rng=random.Random(145)
 def score(perm):
  ix={k:i for i,k in enumerate(['UC']+perm)}
  pairs=[sorted((ix[x],ix[y])) for x,y in edge];cross=sum(a<c<b<d or c<a<d<b for (a,b),(c,d) in itertools.combinations(pairs,2))
  return 100*cross+sum(min(abs(a-b),n-abs(a-b)) for a,b in pairs)
 perm=min((rng.sample(others,n-1) for _ in range(5500)),key=score)
 angle=.38+np.arange(n)*2*np.pi/n
 xy={k:np.array([1.06*np.cos(th),.86*np.sin(th)]) for k,th in zip(['UC']+perm,angle)}
 fig=plt.figure(figsize=(4.7,3.33));ax=fig.add_axes([0,0,1,1]);ax.set_aspect('equal');ax.set_xlim(-1.75,1.75);ax.set_ylim(-1.24,1.24);ax.axis('off')
 radius={k:.158*np.sqrt(v/max(sizes.values())) for k,v in sizes.items()}
 for (i,j),v in edge.items():
  ax.plot(*np.stack((xy[i],xy[j])).T,color='k',lw=1.15+4.3*(v-1)/max(1,max(edge.values())-1),zorder=1)
 def dist(r,x,y):
  b=y-x;return np.linalg.norm(r-x-b*np.clip(np.dot(r-x,b)/np.dot(b,b),0,1))
 labs=[]
 for (i,j),v in sorted(edge.items(),key=lambda z:np.linalg.norm(xy[z[0][0]]-xy[z[0][1]])):
  def merit(t):
   r=xy[i]*(1-t)+xy[j]*t;ds=[np.linalg.norm(r-x)-radius[k] for k,x in xy.items()]+[np.linalg.norm(r-x)-.10 for x in labs]+[dist(r,xy[k],xy[l]) for k,l in edge if (k,l)!=(i,j)]
   return min(min(ds),.20)-.16*abs(t-.5)
  t=max(np.arange(.22,.79,.03),key=merit);r=xy[i]*(1-t)+xy[j]*t;labs.append(r);ax.text(*r,str(v),ha='center',va='center',color='black',fontsize=9,path_effects=[pe.withStroke(linewidth=2.5,foreground='white')],zorder=4)
 for k,pos in xy.items():
  ax.add_artist(plt.Circle(pos,radius[k],fc='blue',ec='blue',zorder=3))
  x,y=pos;txt=f'{k}\n(n={int(sizes[k])})'
  if abs(x)<.40:
   tx,ty=x,y+np.sign(y)*(radius[k]+.13);align='center'
  else:
   tx=x+np.sign(x)*(radius[k]+.045);ty=y;align='left' if x>0 else 'right'
  ax.text(tx,ty,txt,ha=align,va='center',fontsize=9,linespacing=1.08)
 fig.savefig(P/f'net_{p}.png',dpi=450);plt.close(fig)
if __name__=='__main__':
 for p in 'ABCDEF':
  net(p)
  for m in ['split','no_high','balanced_SC']+(['no_SE_proxy','restricted','combined'] if p in 'AB' else []):forest(p,m)
