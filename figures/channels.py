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
c=pd.read_csv('counts.csv')
ch={k:k for k in 'ABCDEF'}
def net(p):
 data=c[c.iloc[:,0]==ch[p]].copy()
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

for p in 'ABC': net(p)
