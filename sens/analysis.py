"""Fit contrast-based random-effects NMA. Run with Python 3, numpy and scipy."""
import csv,math,itertools
from pathlib import Path
import numpy as np
from scipy.linalg import null_space,eigh,block_diag
from scipy.special import gammaln,ndtr
from scipy.optimize import minimize_scalar
from scipy.stats import chi2
P=Path(__file__).resolve().parent
def read(name):
 with open(P/(name+'.csv'),encoding='utf-8-sig') as h:return list(csv.DictReader(h))
def save(name,rows):
 with open(P/(name+'.csv'),'w',encoding='utf-8-sig',newline='') as h:
  w=csv.DictWriter(h,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def num(r,k):return float(r[k]) if r[k]!='' else None
def J(df):return math.exp(gammaln(df/2)-gammaln((df-1)/2)-.5*math.log(df/2)) if df else 1.
def K(df):return 1-(df-2)/(df*J(df)**2)
def prep(rows,alt=''):
 out=[]
 for q in rows:
  r=q.copy();panel=r['panel'];k=r['trial'];m=r['method'];f=lambda s:num(r,s)
  n,b,x,z=map(f,['n1','n0','sd1','sd0']);sd=f('sd_override');df=f('df_override');delta=f('delta')*f('sign');se=f('contrast_se');cov=0
  if alt=='N26_62' and k=='N26':n=b=62
  if m=='MD':
   y=delta;var=se**2
   if k=='N01':cov=23.454423157
  else:
   if df is None and n:df=n+b-2
   if m=='implied':sd=se/math.sqrt(1/n+1/b)
   if m!='d' and sd is None:sd=math.sqrt(((n-1)*x*x+(b-1)*z*z)/(n+b-2))
   if k=='N01':
    oth=next(t for t in rows if t['trial']==k and t['panel']==panel and t['id']!=r['id'])
    h=num(oth,'n1');df=n+b+h-3
    sd=math.sqrt(((n-1)*x*x+(b-1)*z*z+(h-1)*num(oth,'sd1')**2)/df)
    cov=1/b+K(df)*(J(df)/sd)**2*delta*num(oth,'delta')
   if alt in ['sd80','sd120'] and r['flag']=='1':sd*=.8 if alt=='sd80' else 1.2
   if m=='d':y=J(df)*delta;var=(J(df)*se)**2
   elif m=='arms':
    y=J(df)*delta/sd;var=1/n+1/b+K(df)*y*y
   else:
    y=J(df)*delta/sd;var=(J(df)*se/sd)**2+(y*y/(2*df) if df else 0)
   if alt=='V6contrast' and k in ('N05','N08','N07'):
    y=J(df)*f('V6_effect')/sd;var=(J(df)*f('V6_se')/sd)**2+y*y/(2*df)
   if alt=='VRd' and k=='R05889':
    y=J(146)*(-.01);var=(J(146)*.70/3.92)**2
  assert var>0 and math.isfinite(y)
  out.append(dict(**r,denom=sd or '',df_J=df or '',J=J(df) if m!='MD' else '',effect=y,se=math.sqrt(var),cov_shared=cov))
 return out
def conn(a):
 s={'UC'}
 while True:
  t=s.union(*({r['arm'],r['control']} for r in a if s&{r['arm'],r['control']}))
  if s==t:break
  s=t
 return [r for r in a if r['arm'] in s],sorted({x for r in a for x in [r['arm'],r['control']]}-s)
def components(a):
 labels=['UC']+sorted({x for r in a for x in [r['arm'],r['control']]}-{'UC'})
 D=np.array([[int(x==r['arm'])-int(x==r['control']) for x in labels] for r in a],float)
 y=np.array([r['effect'] for r in a]);v=np.diag([r['se']**2 for r in a]);H=np.eye(len(a))
 for i,j in itertools.combinations(range(len(a)),2):
  if a[i]['trial']==a[j]['trial']:
   assert abs(a[i]['cov_shared']-a[j]['cov_shared'])<1e-8 and a[i]['control']==a[j]['control']
   v[i,j]=v[j,i]=a[i]['cov_shared'];H[i,j]=H[j,i]=.5
 assert np.linalg.eigvalsh(v).min()>0
 return labels,D,y,v,H
def gls(X,y,V):
 L=np.linalg.cholesky(V);Z=np.linalg.solve(L,X);t=np.linalg.solve(L,y)
 M=Z.T@Z;C=np.linalg.inv(M);b=C@Z.T@t;e=t-Z@b
 return b,C,float(e@e),float(2*np.log(L.diagonal()).sum()+np.linalg.slogdet(M)[1]+e@e)
def fit(a,tag,verify=False):
 a,disc=conn(a)
 labels,D,y,V,H=components(a);X=D[:,1:];df=len(a)-X.shape[1];assert np.linalg.matrix_rank(X)==X.shape[1]
 Q=gls(X,y,V)[2];t=0.;Qw=0;dw=0
 groups={}
 for ix,r in enumerate(a):
  d=tuple(sorted({z[s] for z in a if z['trial']==r['trial'] for s in ['arm','control']}))
  groups.setdefault(d,[]).append(ix)
 for des,ix in groups.items():
  B=D[ix][:,[labels.index(x) for x in des[1:]]];Qw+=gls(B,y[ix],V[np.ix_(ix,ix)])[2];dw+=len(ix)-B.shape[1]
 di=df-dw;Qi=max(0,Q-Qw)
 # Maximise restricted likelihood in the independent residual subspace.
 if df:
  U=null_space(X.T);lam,E=eigh(U.T@V@U,U.T@H@U);z2=(E.T@U.T@y)**2
  def obj(t):return float((np.log(lam+t)+z2/(lam+t)).sum())
  hi=2*max(z2.max(),1.);g=np.r_[0,np.geomspace(min(lam)*1e-9,hi,170)]
  cand=[0.]
  for j in range(1,len(g)-1):
   if obj(g[j])<=min(obj(g[j-1]),obj(g[j+1])):cand.append(minimize_scalar(obj,bounds=(g[j-1],g[j+1]),method='bounded',options={'xatol':1e-13}).x)
  t=min(cand,key=obj)
 b,C,_,v=gls(X,y,V+t*H)
 if verify:
  # Independent direct restricted-likelihood optimisation and change of reference.
  if df:
   a2=minimize_scalar(lambda u:gls(X,y,V+u*H)[3],bounds=(0,hi),method='bounded',options={'xatol':1e-12})
   assert abs(min(a2.fun,gls(X,y,V)[3])-v)<1e-7
  b2,c2,_,_=gls(D[:,:-1],y,V+t*H)
  M=np.vstack((np.zeros(len(b)),np.eye(len(b))))[:-1]-np.eye(len(b))[-1]
  assert np.allclose(b2,M@b) and np.allclose(c2,M@C@M.T)
 b=np.r_[0,b];C=np.pad(C,((1,0),(1,0)));dif=b[:,None]-b
 se=np.sqrt(np.maximum(0,C.diagonal()[:,None]+C.diagonal()-2*C))
 Z=dif/(se+np.eye(len(b)));ps=(ndtr(Z).sum(1)-.5)/(len(b)-1)
 assert abs(ps.mean()-.5)<1e-10
 p=a[0]['panel'];base=dict(model=tag,panel=p,outcome=a[0]['outcome'],measure='SMD' if p in 'AB' else 'MD',unit={'A':'SD','B':'SD','C':'MET','D':'m','E':'mL/kg/min','F':'mL/kg/min'}[p])
 s=dict(**base,trials=len(set(r['trial'] for r in a)),contrasts=len(y),nodes=len(b),Q=Q,df=df,pQ=chi2.sf(Q,df) if df else '',I2=100*max(0,1-df/Q) if Q>0 and df else (0 if df else ''),tau=math.sqrt(t) if df else '',tau2=t if df else '',Qwithin=Qw,dfwithin=dw,Qbetween=Qi,dfbetween=di,pbetween=chi2.sf(Qi,di) if di else '',disconnected=' '.join(disc))
 def effect(i,j):
  m=dif[i,j];h=se[i,j]
  return dict(effect=m,se=h,lower=m-1.959963984540054*h,upper=m+1.959963984540054*h,p=2*ndtr(-abs(Z[i,j]))) if i!=j else dict(effect=0,se='',lower='',upper='',p='')
 def direct(i,j):return len({r['trial'] for r in a if {labels[i],labels[j]}<=set(next(d for d,ix in groups.items() if a.index(r) in ix))})
 ranking=[dict(**base,rank=rank+1,treatment=labels[i],Pscore=ps[i],**effect(i,0),direct_UC=direct(i,0) if i else '',trials_node=len({a[k]['trial'] for k in np.flatnonzero(D[:,i])})) for rank,i in enumerate(np.argsort(-ps))]
 pairs=[dict(**base,treatment=labels[i],comparator=labels[j],**effect(i,j),P_component=ndtr(Z[i,j]),direct=direct(i,j)) for i,j in itertools.permutations(range(len(b)),2)] if verify else []
 return s,ranking,pairs
def run():
 raw=read('input');data=prep(raw);save('effects',data)
 assert len(set(r['trial'] for r in data))==71 and len(set((r['trial'],r['panel']) for r in data))==110
 sums=[];ranks=[];pairs=[];loo=[]
 for j,p in enumerate('ABCDEF'):
  a=[r for r in data if r['panel']==p]
  variants={'all':a,'no_high':[r for r in a if r['risk']!='H']}
  if p in 'AB':
   variants.update(no_SE_proxy=[r for r in a if r['scale_source']!='模型 SE 代理'],restricted=[r for r in a if r['flag']=='0'])
   for name in (['sd80','sd120','V6contrast','VRd'] if p=='A' else ['sd80','sd120','V6contrast','N26_62']):
    variants[name]=[r for r in prep(raw,name) if r['panel']==p]
  if p=='A':variants['omit_EQsum']=[r for r in a if r['trial']!='R05724']
  if p=='C':variants['omit_N30']=[r for r in a if r['trial']!='N30']
  for tag,b in variants.items():
   s,r,l=fit(b,tag,tag=='all');sums.append(s);ranks.extend(r);pairs.extend(l)
   if tag=='all':
    assert [s['trials'],s['nodes'],s['df']]==[[52,22,13,11,6,6][j],[10,10,8,6,6,5][j],[44,14,6,7,1,2][j]]
    print(p,round(s['I2'],2),round(s['tau'],3),s['pbetween'])
    for row in r:print(row['treatment'],*(round(row[x],3) if row[x]!='' else '-' for x in ['Pscore','effect','lower','upper']))
  for trial in sorted({r['trial'] for r in a}):
   s,r,_=fit([z for z in a if z['trial']!=trial],'LOO')
   miss=sorted({u[k] for u in a for k in ['arm','control']}-{z['treatment'] for z in r})
   loo.append(dict(panel=p,removed=trial,trials=s['trials'],nodes=s['nodes'],unavailable=' '.join(miss),df=s['df'],tau=s['tau'],I2=s['I2'],first=r[0]['treatment'],Pscore=r[0]['Pscore'],effect=r[0]['effect'],lower=r[0]['lower'],upper=r[0]['upper'],order=' > '.join(z['treatment'] for z in r)))
 save('networks',sums);save('rankings',ranks);save('pairwise',pairs);save('leave_one_out',loo)
if __name__=='__main__':run()
