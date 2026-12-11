"""Run from this folder. Set OPENBLAS_NUM_THREADS=1. Needs numpy, scipy."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from analysis import read,save,prep,conn,components
from scipy.linalg import eigh
from scipy.special import ndtr,roots_legendre,softmax
from scipy.optimize import brentq
import numpy as np,collections,csv
from pathlib import Path
from functools import lru_cache
RNG=np.random.default_rng(710624)
cov={(r['panel'],r['trial']):r for r in read('moderators')}
data=prep(read('input'))
units=dict(zip('ABCDEF',[1.,1.,2.,50.,5.,5.]))
def calc(X,y,V,H,s,scale,m,inc):
 # Whiten heterogeneity then diagonalize within-study variance. Orthogonal basis jacobian retained.
 lam,E=eigh(V,H)
 Z=E.T@X;t=E.T@y
 tscale=s*scale
 g,w=roots_legendre(m);tau=(g+1)*6*tscale
 W=1/(lam+tau[:,None]**2)
 prior=np.repeat(10*s,X.shape[1])
 if inc:prior[-1]=5*s
 A=Z.T@(W[:,:,None]*Z[None,:,:])+np.diag(prior**-2)
 C=np.linalg.inv(A)
 h=(W*t)@Z
 b=np.einsum('ijk,ik->ij',C,h)
 const=len(y)*np.log(2*np.pi)+np.linalg.slogdet(H)[1]
 ld=const-np.log(W).sum(axis=1)
 obj=ld+(W*t**2).sum(axis=1)-(h*b).sum(axis=1)+np.linalg.slogdet(A)[1]
 weights=softmax(np.log(w)-.5*(obj+(tau/tscale)**2))
 tb=weights@tau;bb=weights@b
 dmean=weights@(ld+(W*(t-b@Z.T)**2).sum(axis=1)+X.shape[1]-(C.diagonal(axis1=1,axis2=2)/prior**2).sum(axis=1))
 dhat=const+np.log(lam+tb**2).sum()+((t-Z@bb)**2/(lam+tb**2)).sum()
 out=dict(tau=tb,tau2=weights@(tau**2),pD=dmean-dhat,Dbar=dmean,DIC=2*dmean-dhat)
 if inc:
  mu=b[:,-1]*inc;sd=C[:,-1,-1]**.5*inc
  lo,hi=np.min(mu-12*sd),np.max(mu+12*sd)
  q=lambda a:brentq(lambda y:weights@ndtr((y-mu)/sd)-a,lo,hi)
  out.update(beta=weights@mu,lower=q(.025),upper=q(.975))
 if m==384:
  # Four independent samples from quadrature mixture to check posterior mean numerical accuracy.
  j=RNG.choice(m,(4,10000),p=weights)
  sims={'tau':tau[j]}
  if inc:sims['beta']=mu[j]+sd[j]*RNG.normal(size=j.shape)
  for name,v in sims.items():
   out[name+'_mc_sd_error']=abs(v.mean()-out[name])/v.std()
 return out
save_rows=[];checks=[];summary=[];coefs=[];cache={}
def fit(p,a,x,name,scale):
 labels,D,y,V,H=components(a);X=D[:,1:];inc=0.
 if x is not None:
  distinct={r['trial']:v for r,v in zip(a,x)};z=np.array(list(distinct.values()));inc=1/z.std(ddof=0)
  X=np.c_[X,(-D[:,0])*(np.array(x)-z.mean())*inc]
 key=(p,tuple(r['id'] for r in a),name,scale)
 if key in cache:return cache[key]
 b1,b=[calc(X,y,V,H,units[p],scale,m,inc) for m in [192,384]]
 err=max(abs(b1[t]-b[t])/(1+abs(b[t])) for t in b1)
 b.update(panel=p,model=name,prior_multiplier=scale,k=len(set(r['trial'] for r in a)),nodes=len(labels),df=len(y)-X.shape[1],grid_error=err,trial_ids=' '.join(sorted(set(r['trial'] for r in a))))
 cache[key]=b;save_rows.append(b);return b
for p in 'ABCDEF':
 raw=[r for r in data if r['panel']==p]
 for sf in [1,2]:fit(p,raw,None,'Unadjusted',sf)
 for name,div in [('year',10),('months',3),('age',10),('female',10),('MI',1),('PCI',1),('SC',1),('uc_mean',dict(zip('ABCDEF',[10,1000,1,50,5,5]))[p])]:
  a,disc=conn([r for r in raw if cov[p,r['trial']].get(name,'')!=''])
  if not a:continue
  x=[float(cov[p,r['trial']][name])/div for r in a]
  labels,D,y,V,H=components(a)
  X=np.c_[D[:,1:],(-D[:,0])*x]
  status='Fitted'
  if np.linalg.matrix_rank(X)<X.shape[1]:status='No independent slope'
  elif len(a)<=X.shape[1]:status='No residual df'
  k=len(set(r['trial'] for r in a));z=np.array(list({r['trial']:v for r,v in zip(a,x)}.values()))
  checks.append(dict(panel=p,model=name,k=k,minimum=z.min()*div,maximum=z.max()*div,positive=int(z.sum()) if name in ['MI','PCI','SC'] else '',nodes=len(labels),status=status,excluded_nodes=' '.join(disc)))
  for sf in [1,2]:
   b=fit(p,a,None,'Unadjusted',sf)
   if status!='Fitted':continue
   c=fit(p,a,x,name,sf)
   dif=c['DIC']-b['DIC']
   summary.append(dict(panel=p,model=name,prior_multiplier=sf,k=k,nodes=len(labels),df=c['df'],beta=c['beta'],lower=c['lower'],upper=c['upper'],tau0=b['tau'],tau1=c['tau'],tau2_0=b['tau2'],tau2_1=c['tau2'],dic0=b['DIC'],dic1=c['DIC'],delta=dif,signal=int(dif<=-5 and c['lower']*c['upper']>0 and c['tau']<b['tau'])))
keys=list(dict.fromkeys(k for r in save_rows for k in r))
save('models',[{k:r.get(k,'') for k in keys} for r in save_rows]);save('comparisons',summary);save('support',checks)
print('Max quad',max(r['grid_error'] for r in save_rows),'Max MC',max(r.get(k,0) for r in save_rows for k in ['tau_mc_sd_error','beta_mc_sd_error']))
for r in summary:
 if r['prior_multiplier']==1:print(*(round(v,3) if isinstance(v,float) else v for v in r.values()))
loo=[]
for r in summary:
 if not (r['signal'] and r['prior_multiplier']==1):continue
 p,name=r['panel'],r['model']
 div=dict(year=10,months=3,age=10,female=10,PCI=1,MI=1,SC=1,uc_mean=dict(zip('ABCDEF',[10,1000,1,50,5,5]))[p])[name]
 raw,_=conn([z for z in data if z['panel']==p and cov[p,z['trial']].get(name,'')!=''])
 for k in sorted(set(z['trial'] for z in raw)):
  a,disc=conn([z for z in raw if z['trial']!=k])
  x=[float(cov[p,z['trial']][name])/div for z in a]
  labels,D,y,V,H=components(a)
  X=np.c_[D[:,1:],(-D[:,0])*x]
  rec=dict(panel=p,model=name,removed=k,nodes=len(labels),status='Unavailable',beta='',lower='',upper='',delta='',tau0='',tau1='',signal='')
  if np.linalg.matrix_rank(X)==X.shape[1] and len(a)>X.shape[1]:
   b=fit(p,a,None,'Unadjusted',1);c=fit(p,a,x,name,1)
   dif=c['DIC']-b['DIC']
   rec.update(status='Fitted',beta=c['beta'],lower=c['lower'],upper=c['upper'],delta=dif,tau0=b['tau'],tau1=c['tau'],signal=int(dif<=-5 and c['lower']*c['upper']>0 and c['tau']<b['tau']))
  loo.append(rec)
if loo:save('moderator_influence',loo)
