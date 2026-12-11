"""Independent validation. Run in reg/ with Python 3 and a C++ compiler."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from analysis import *
import ctypes as ct,subprocess
from scipy.stats import rankdata,norm
subprocess.run(['g++','-O3','-shared','-fPIC','sampler.cpp','-o','walk.so'],check=True)
walk=ct.CDLL(str(P/'walk.so')).walk
ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
walk.argtypes=[ct.c_int,ptr,ptr,ct.c_double,ptr,ptr,ptr,ct.c_double];walk.restype=ct.c_double
rng=np.random.default_rng(71662026)
data=prep(read('input'));cov={(r['panel'],r['trial']):r for r in read('moderators')}
def diag(v):
 def rh(q):
  z=norm.ppf((rankdata(q)-.375)/(q.size+.25)).reshape(8,-1)
  return np.sqrt(1+(np.var(z.mean(1),ddof=1)/z.var(1,ddof=1).mean()-1/z.shape[1]))
 return max(rh(v),rh(abs(v-np.median(v)))),len(v)*v.var(ddof=1)/(100*v.reshape(-1,100).mean(1).var(ddof=1))
result=[]
for r in read('models'):
 p=r['panel'];name=r['model'];sf=int(r['prior_multiplier']);ids=r['trial_ids'].split()
 a=[q for q in data if q['panel']==p and q['trial'] in ids]
 labels,D,y,V,H=components(a);X=D[:,1:];s=dict(zip('ABCDEF',[1.,1.,2.,50.,5.,5.]))[p]
 adj=name!='Unadjusted'
 if adj:
  div=dict(year=10,months=3,age=10,female=10,PCI=1,MI=1,SC=1,uc_mean=dict(zip('ABCDEF',[10,1000,1,50,5,5]))[p])[name]
  z={k:float(cov[p,k][name])/div for k in ids};inc=1/np.std(list(z.values()))
  X=np.c_[X,-D[:,0]*(np.array([z[q['trial']] for q in a])-np.mean(list(z.values())))*inc]
 prior=np.full(X.shape[1],10*s)
 if adj:prior[-1]=5*s
 # Exact marginal y | tau after integrating all Gaussian coefficients.
 lam,U=eigh(V+(X*prior**2)@X.T,H);q=(U.T@y)**2
 ts=np.empty((4,10000));acc=[]
 for j,start in enumerate([.01,.2,1,3]):
  acc.append(walk(len(y),lam,q,s*sf,rng.normal(size=150000),np.log(rng.random(150000)),ts[j],start*s*sf))
 t=ts.ravel();lv,E=eigh(V,H);Z=E.T@X;u=E.T@y
 const=len(y)*np.log(2*np.pi)+np.linalg.slogdet(H)[1]
 B=[];dev=[]
 for tt in np.array_split(t,20):
  W=1/(lv+tt[:,None]**2)
  C=np.linalg.inv(Z.T@(W[:,:,None]*Z[None,:,:])+np.diag(prior**-2))
  b=np.einsum('ijk,ik->ij',C,(W*u)@Z)+np.einsum('ijk,ik->ij',np.linalg.cholesky(C),rng.normal(size=(len(tt),len(prior))))
  B.append(b);dev.extend(const-np.log(W).sum(1)+(W*(u-b@Z.T)**2).sum(1))
 B=np.vstack(B);tb=t.mean();dh=const+np.log(lv+tb**2).sum()+((u-Z@B.mean(0))**2/(lv+tb**2)).sum()
 dic=2*np.mean(dev)-dh
 pairs=[diag(v) for v in [t,*B.T]]
 row=dict(panel=p,model=name,prior_multiplier=sf,trial_ids=r['trial_ids'],accept_min=min(acc),accept_max=max(acc),max_rank_split_Rhat=max(i[0] for i in pairs),min_batch_ESS=min(i[1] for i in pairs),tau=tb,tau_error_sd=abs(tb-float(r['tau']))/t.std(),DIC=dic,DIC_error=dic-float(r['DIC']),beta='',lower='',upper='',beta_error_sd='',lower_error_sd='',upper_error_sd='')
 if adj:
  z=B[:,-1]*inc
  for key,val in zip(['beta','lower','upper'],[z.mean(),*np.quantile(z,[.025,.975])]):
   row[key]=val;row[key+'_error_sd']=abs(val-float(r[key]))/z.std()
 result.append(row);save('mcmc',result)
 print(len(result),p,name,row['max_rank_split_Rhat'],row['DIC_error'],flush=True)
checks=[]
for r in read('comparisons'):
 x=next(v for v in result if all(str(v[k])==r[k] for k in ['panel','model','prior_multiplier']))
 u=next(v for v in result if v['model']=='Unadjusted' and all(v[k]==x[k] for k in ['panel','trial_ids','prior_multiplier']))
 delta=x['DIC']-u['DIC'];flag=int(delta<=-5 and x['tau']<u['tau'] and x['lower']*x['upper']>0)
 checks.append(dict(panel=x['panel'],model=x['model'],prior_multiplier=x['prior_multiplier'],delta_DIC=delta,quadrature_delta_DIC=r['delta'],signal=flag,quadrature_signal=r['signal']))
save('mcmc_comparisons',checks)
