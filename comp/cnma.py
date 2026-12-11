"""Reproduce contrast-based component NMA. All fits use the local CSV files."""
from pathlib import Path
from itertools import combinations
import math,csv
import numpy as np
from scipy.linalg import eigh,null_space
from scipy.stats import chi2,norm
from scipy.optimize import minimize_scalar
P=Path(__file__).resolve().parent
def read(name):
 with (P/(name+'.csv')).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def write(name,rows):
 with (P/(name+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
codes='SMS SMT APP WEB WRM VC VR SC'.split()
# Exploratory clinical candidates: digital coaching, monitoring, app delivery,
# video supervision, and modification by ongoing supervised on-site training.
candidates=['SMT*WRM','APP*WRM','SMT*APP','VC*WRM','SMT*SC','WRM*SC','APP*SC']
arms=read('arms');lookup={(r['trial'],r['node']):r for r in arms}
rows=read('contrasts')
assert len(arms)==len(lookup)==143 and len(rows)==113 and len({r['trial'] for r in rows})==71
assert {(r['trial'],r[k]) for r in rows for k in ['arm','control']}==set(lookup)
def code(r,mode):
 if mode=='node_only':return frozenset(r['node'].split('+'))
 a={c for c in codes if int(r[c])}
 if mode=='no_SC':a.discard('SC')
 if mode=='alt_all' or mode=='alt_'+r['arm_id']:
  for x in r['alternate'].split():
   if x[0]=='+':a.add(x[1:])
   else:a.discard(x[1:])
 return frozenset(a)
def label(a):return '+'.join(c for c in codes+['UC'] if c in a) or 'Base'
def rank(X):return np.linalg.matrix_rank(X,tol=1e-9)
def orth(X):
 u,s,v=np.linalg.svd(X,full_matrices=False);return u[:,s>1e-9]
def gls(X,y,V):
 L=np.linalg.cholesky(V);A=np.linalg.solve(L,X);b=np.linalg.solve(L,y)
 inv=np.linalg.pinv(A,rcond=1e-10);beta=inv@b;cov=inv@inv.T;e=b-A@beta
 return beta,cov,float(e@e)
def reml(X,y,V,H,check=False):
 # Error contrasts diagonalise V + t H on the residual space.
 U=null_space(X.T,rcond=1e-10)
 if U.shape[1]==0:return 0.
 lam,T=eigh(U.T@V@U,U.T@H@U);z2=(T.T@U.T@y)**2
 def obj(t):return float((np.log(lam+t)+z2/(lam+t)).sum())
 hi=2*max(z2.max(),1.);grid=np.r_[0,np.geomspace(min(lam)*1e-10,hi,120)];v=np.array([obj(x) for x in grid])
 cand=[0.]
 for j in range(1,len(grid)-1):
  if v[j]<v[j+1] and v[j]<=v[j-1]:
   cand.append(minimize_scalar(obj,bounds=(grid[j-1],grid[j+1]),method='bounded',options={'xatol':1e-12}).x)
 t=min(cand,key=obj)
 if check:
  B=orth(X)
  def direct(u):
   A=V+u*H
   return np.linalg.slogdet(A)[1]+np.linalg.slogdet(B.T@np.linalg.solve(A,B))[1]+gls(B,y,A)[2]
  trial=minimize_scalar(direct,bounds=(0,hi),method='bounded',options={'xatol':1e-12})
  assert abs(direct(t)-min(trial.fun,direct(0)))<2e-7
 return t
def pchi(q,df):return float(chi2.sf(max(0,q),df)) if df>0 else ''
def value(a,b):return int(all(t in a for t in b.split('*')))
def estimate(X,coef,cov,v):
 # A contrast is identified iff it is in the row space.
 if np.linalg.norm(v-v@np.linalg.pinv(X,rcond=1e-10)@X)>1e-7:
  return dict(estimable=0,effect='',se='',lower='',upper='',p='')
 y=float(v@coef);se=math.sqrt(max(0,float(v@cov@v)));h=norm.ppf(.975)*se
 return dict(estimable=1,effect=y,se=se,lower=y-h,upper=y+h,p=2*norm.sf(abs(y/se)) if se else '')
def fit(panel,mode='main',omit=None,select=False):
 a=[r for r in rows if r['panel']==panel and r['trial']!=omit and not (
 (mode=='no_high' and r['risk']=='H') or (mode=='restricted' and r['flag']=='1') or
 (mode=='no_proxy' and r['scale_source']=='模型 SE 代理') or (mode=='omit_N30' and r['trial']=='N30') or
 (mode=='omit_N03' and r['trial']=='N03'))]
 prof=[tuple(code(lookup[r['trial'],r[k]],mode) for k in ['arm','control']) for r in a]
 levels=sorted(set.union(*[set(x) for x in prof]),key=label)
 terms=[c for c in codes+['UC'] if any(c in t for t in levels)]
 D=np.array([[int(i==t)-int(j==t) for t in levels] for i,j in prof],float)
 def Xof(names):return D@np.array([[value(t,c) for c in names] for t in levels],float)
 X=Xof(terms);y=np.array([float(r['effect']) for r in a]);V=np.diag([float(r['se'])**2 for r in a]);H=np.eye(len(a))
 for i,j in combinations(range(len(a)),2):
  if a[i]['trial']==a[j]['trial']:
   assert a[i]['control']==a[j]['control'] and abs(float(a[i]['cov_shared'])-float(a[j]['cov_shared']))<1e-8
   V[i,j]=V[j,i]=float(a[i]['cov_shared']);H[i,j]=H[j,i]=.5
 assert np.linalg.eigvalsh(V).min()>0 and rank(np.column_stack((D,X)))==rank(D)
 k=len(set(r['trial'] for r in a));n=len(a);rn=rank(D);rc=rank(X)
 unit={'A':'SMD','B':'SMD','C':'MET','D':'m','E':'mL/kg/min','F':'mL/kg/min'}[panel]
 base=dict(panel=panel,outcome=a[0]['outcome'],scenario=mode,omitted=omit or '',unit=unit)
 stdq=gls(D,y,V)[2];stdt=reml(D,y,V,H,select) if select else None
 fits={};diag=[]
 def evaluate(inter):
  names=terms+list(inter);M=Xof(names);rk=rank(M);df=n-rk;dd=rn-rk
  if inter and rk<rc+len(inter):return
  q=gls(M,y,V)[2];dq=max(0.,q-stdq);tau2=reml(M,y,V,H,select and not inter)
  beta,C,_=gls(M,y,V+tau2*H)
  if select and not inter:
   # Independent GLS check using a full-rank QR/SVD basis.
   B=orth(M);W=np.linalg.inv(V+tau2*H);cov=np.linalg.inv(B.T@W@B)
   assert np.allclose(M@beta,B@cov@B.T@W@y) and np.allclose(M@C@M.T,B@cov@B.T)
  if select and not inter:
   vv=V+stdt*H;qd0=max(0,gls(M,y,vv)[2]-gls(D,y,vv)[2])
  else:qd0=''
  tag=' + '.join(inter) or 'additive'
  rec=dict(**base,model=tag,trials=k,contrasts=n,profiles=len(levels),net_parts=len(levels)-rn,rank_standard=rn,rank_model=rk,df=df,Q=q,I2=100*max(0,1-df/q) if df and q else (0 if df else ''),tau=math.sqrt(tau2) if df else '',tau2=tau2 if df else '',Q_standard=stdq,tau_standard=math.sqrt(stdt) if stdt is not None and n>rn else '',deltaQ=dq,deltaDF=dd,p_add=pchi(dq,dd),cutoff=pchi(2*dd,dd),fit_status='untestable' if dd==0 else 'lack of fit' if dq>2*dd else 'compatible',gain_vs_add=max(0,diag[0]['Q']-q) if inter else 0,p_gain=pchi(max(0,diag[0]['Q']-q),len(inter)) if inter else '',parent='',gain_parent='',p_parent='',deltaQ_RE=qd0,p_RE=pchi(qd0,dd) if qd0!='' else '',preferred='')
  fits[inter]=(rec,names,M,beta,C);diag.append(rec)
 evaluate(())
 add=diag[0];chosen=() if add['fit_status']=='compatible' else None
 reason={'compatible':'additive compatible','untestable':'no independent additivity test','lack of fit':'no adequate reduced interaction model'}[add['fit_status']]
 if select:
  for c in candidates:
   if any(value(t,c) for t in levels):evaluate((c,))
  ones=[i for i in fits if len(i)==1]
  improved=[i for i in ones if fits[i][0]['gain_vs_add']>2]
  usable=[i for i in improved if fits[i][0]['fit_status']=='compatible']
  if add['fit_status']=='lack of fit' and usable:
   chosen=min(usable,key=lambda i:fits[i][0]['Q']);reason='single interaction'
  if add['fit_status']=='lack of fit' and improved:
   for c,d in combinations(ones,2):
    if c not in improved and d not in improved:continue
    it=c+d;evaluate(it)
    if it not in fits:continue
    parent=min([c,d],key=lambda i:fits[i][0]['Q']);z=fits[it][0]
    z['parent']=fits[parent][0]['model'];z['gain_parent']=max(0,fits[parent][0]['Q']-z['Q']);z['p_parent']=pchi(z['gain_parent'],1)
   two=[i for i in fits if len(i)==2 and fits[i][0]['gain_parent']>2 and fits[i][0]['fit_status']=='compatible']
   if chosen is None and two:chosen=min(two,key=lambda i:fits[i][0]['Q']);reason='two interactions'
  if chosen:
   ties=[i for i in fits if len(i)==len(chosen) and rank(np.column_stack((fits[i][2],fits[chosen][2])))==rank(fits[chosen][2])]
   if len(ties)>1:chosen=None;reason='indistinguishable interaction terms'
  preferred=fits[chosen][0]['model'] if chosen is not None else 'profile NMA'
  for z in diag:z['preferred']=preferred
 else:preferred=''
 eff=[];ctx=[]
 for it in ([(),chosen] if chosen else [()]):
  rec,names,M,beta,C=fits[it]
  for j,c in enumerate(names):
   v=np.eye(len(names))[j];yes=np.flatnonzero(M[:,j]);trial_ids=sorted(set(a[k]['trial'] for k in yes))
   direct={a[k]['trial'] for k,(t,u) in enumerate(prof) if t^u=={c}}
   est=estimate(M,beta,C,v)
   eff.append(dict(**base,model=rec['model'],component=c,differing_trials=len(trial_ids),isolated_trials=len(direct),**est,df=rec['df'],trial_ids=' '.join(trial_ids),isolated_ids=' '.join(sorted(direct))))
   if it and '*' not in c:
    partners=sorted({q for t in it if c in t.split('*') for q in t.split('*') if q!=c})
    for combo in sorted({tuple(u for u in partners if u in t) for t in levels if c in t} | {()}):
     vv=v.copy()
     for q in combo:
      ix=next(k for k,t in enumerate(names) if set(t.split('*'))=={q,c});vv[ix]=1
     ctx.append(dict(**base,model=rec['model'],component=c,partners=' + '.join(combo) or 'none',**estimate(M,beta,C,vv)))
  if mode=='main':assert len([r for r in eff if not r['estimable'] and r['model']=='additive'])==0
 design=[]
 if select:
  for j,(u,v) in enumerate(prof):
   r=a[j];design.append(dict(panel=panel,trial=r['trial'],record=r['id'],arm=r['arm'],control=r['control'],profile1=label(u),profile0=label(v),effect=y[j],se=float(r['se']),cov_shared=float(r['cov_shared']),**{t:int(t in u)-int(t in v) for t in codes}))
 summary=dict(**add,decision=reason if select else '')
 return summary,eff,diag,ctx,design
def run():
 main=[];eff=[];diag=[];ctx=[];design=[];other=[];se=[];loo=[]
 for p in 'ABCDEF':
  a,b,c,d,e=fit(p,select=True);main.append(a);eff+=b;diag+=c;ctx+=d;design+=e
  print(p,a['trials'],a['fit_status'],a['preferred'],a['decision'],a['p_add'],a['p_RE'])
  for r in b:
   if r['model']=='additive':print(r['component'],r['differing_trials'],r['isolated_trials'],*(round(r[j],3) if r[j]!='' else '-' for j in ['effect','lower','upper','p']))
  ids={r['trial'] for r in rows if r['panel']==p}
  modes=['no_high','no_SC','node_only','alt_all']+(['restricted','no_proxy'] if p in 'AB' else [])+(['omit_N30','omit_N03'] if p=='C' else [])+['alt_'+r['arm_id'] for r in arms if r['trial'] in ids and r['alternate']]
  for m in modes:
   s,b,*_=fit(p,m);other.append(s);se+=b
  for i in sorted(ids):
   s,b,*_=fit(p,'leave_one_out',i);loo.extend(dict(**r,trials=s['trials'],tau=s['tau'],fit_status=s['fit_status']) for r in b)
 for name,tab in [('summary',main),('effects',eff),('model_tests',diag),('design',design),('sensitivity',other),('sensitivity_effects',se),('leave_one_out',loo),('conditional_effects',ctx)]:
  if tab:write(name,tab)
if __name__=='__main__':run()
