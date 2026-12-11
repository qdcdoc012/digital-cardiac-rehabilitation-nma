"""Exchangeable treatment-by-variance interactions. Run in cert/ with OPENBLAS_NUM_THREADS=1."""
from pathlib import Path
import numpy as np,pandas as pd,itertools
from scipy.special import logsumexp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import linregress,norm
O=['QoL','PA','MET','6MWD','VO2peak','VO2max']
M=dict(zip(O,[.5,.5,1,25,1,1]))
df=pd.read_csv('effects.csv');df['outcome']=df.panel.map(dict(zip('ABCDEF',O)))
pairs=pd.read_csv('../net/contrasts.csv')
def sample(o,fac=1):
 q=df[df.outcome==o].reset_index(drop=True);m=M[o];y=q.effect.to_numpy()/m
 labels=sorted((set(q.arm)|set(q.control))-{'UC'});k=len(labels)
 X=np.array([[int(t==a)-int(t==b) for t in labels] for a,b in zip(q.arm,q.control)])
 v=q.se.to_numpy()**2;meanv=q.assign(v=v).groupby('trial').v.transform('mean').to_numpy();x=(meanv-meanv.min())/np.ptp(meanv)
 V=np.diag(v/m**2);H=np.eye(len(q))
 for i,j in itertools.combinations(q.index,2):
  if q.trial[i]==q.trial[j]:
   V[i,j]=V[j,i]=q.cov_shared[i]/m**2;H[i,j]=H[j,i]=.5
 A=np.column_stack((X,X*x[:,None]))
 # posterior grid in log(tau), log(slope SD), integrate all Gaussian parameters analytically
 grid=np.geomspace(.00002,20,141);ng=len(grid)
 prior=np.zeros((ng,k*2,k*2));prior[:,:k,:k]=100*np.eye(k);prior[:,k:,k:]=(2*fac)**2+grid[:,None,None]**2*np.eye(k)
 pinv=np.linalg.inv(prior);pld=np.linalg.slogdet(prior)[1]
 ll=[];B=[];L=[]
 for tau in grid:
  C=V+H*tau**2;W=np.linalg.inv(C);b=A.T@W@y
  P=pinv+A.T@W@A;cov=np.linalg.inv(P);mu=cov@b
  ll.append(-.5*(np.linalg.slogdet(C)[1]+pld+np.linalg.slogdet(P)[1]+y@W@y-mu@b+(tau/2)**2+(grid/(2*fac))**2)+np.log(tau)+np.log(grid))
  B.append(mu[:,:k]);L.append(np.linalg.cholesky(cov[:,:k,:k]))
 ll=np.array(ll);B=np.array(B);L=np.array(L);mass=np.exp(ll-logsumexp(ll))
 condx=np.exp(ll-logsumexp(ll,axis=0)).cumsum(axis=0).T.copy()
 condy=np.exp(ll-logsumexp(ll,axis=1)[:,None]).cumsum(axis=1)
 chains=[]
 for c in range(3):
  rng=np.random.default_rng(7100+O.index(o)*33+c);i,j=0,[50,100,119][c];keep=[]
  for t,(u,vv) in enumerate(rng.uniform(size=(70000,2))):
   i=condx[j].searchsorted(u);j=condy[i].searchsorted(vv)
   if t>=20000 and t%10==0:keep.append((i,j))
  ii,jj=np.array(keep).T
  z=B[ii,jj]+(L[ii,jj]@rng.normal(size=(5000,k,1)))[:,:,0]
  chains.append(np.column_stack([z*m,np.zeros(5000),grid[ii]*m,grid[jj]*m]))
 chains=np.array(chains);labels+=['UC']
 def rh(z):
  z=z.reshape(6,2500);return np.sqrt(1-1/2500+z.mean(1).var(ddof=1)/z.var(1,ddof=1).mean())
 out=[]
 for r in pairs.query('outcome==@o').itertuples():
  z=chains[:,:,labels.index(r.a)]-chains[:,:,labels.index(r.b)];lo,hi=np.quantile(z,[.025,.975]);avg=z.mean()
  nflag=int(not(lo<=r.estimate<=hi))+int(not(r.lower<=avg<=r.upper))
  out.append(dict(outcome=o,a=r.a,b=r.b,post_mean=avg,crl=lo,cru=hi,nflag=nflag,rhat=rh(z),min_variance=meanv.min(),max_variance=meanv.max(),tau_rhat=rh(chains[:,:,-2]),sd_rhat=rh(chains[:,:,-1]),tau_post=chains[:,:,-2].mean(),slope_sd_post=chains[:,:,-1].mean(),edge_mass=mass[[0,-1]].sum()+mass[:,[0,-1]].sum(),slope_prior_scale=2*fac*m))
 return out
def funnels():
 d=pd.read_csv('../net/direct_trials.csv');fig,axes=plt.subplots(1,2,figsize=(9,4.2));j=0;tests=[]
 for (o,a,b),g in d.groupby(['outcome','a','b']):
  if len(g)<10:continue
  r=linregress(1/g.se,g.y/g.se);from scipy.stats import t
  tests.append(dict(outcome=o,a=a,b=b,k=len(g),intercept=r.intercept,p=2*t.sf(abs(r.intercept/r.intercept_stderr),len(g)-2)))
  ax=axes[j];j+=1;z=np.linspace(0,g.se.max()*1.08,200)
  lim=max(np.max(np.abs(g.y))*1.1,z.max()*2.8)
  ax.set_facecolor('#989898')
  for v,c in [(2.576,'#bdbdbd'),(1.96,'#dddddd'),(1.645,'white')]:ax.fill_betweenx(z,-z*v,z*v,color=c)
  ax.axvline(0,color='black',ls=':',lw=.8);ax.scatter(g.y,g.se,s=27,facecolors='#235f85',edgecolors='black',lw=.55);ax.set(xlim=(-lim,lim),ylim=(z.max(),0),xlabel='Standardised mean difference',ylabel='Standard error')
  ax.set_title(f'{a} vs {b} ({len(g)} trials)',fontsize=12)
 fig.tight_layout();fig.savefig('funnels.png',dpi=360);pd.DataFrame(tests).to_csv('funnel_tests.csv',index=False)
if __name__=='__main__':
 funnels()
 for fac in [1]:
  r=pd.DataFrame(sum([sample(o,fac) for o in O],[]));r.to_csv('small_study'+str(fac)+'.csv',index=False);print(r.groupby('outcome')[['nflag','rhat','tau_rhat','sd_rhat','edge_mass']].max())
