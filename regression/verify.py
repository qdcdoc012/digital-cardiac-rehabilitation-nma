"""Independent direct-covariance evaluation and consistency checks. Run after run.py."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.integrate import quad_vec
from scipy.special import ndtr
from analysis import read,prep,components
raw=prep(read('input'));cov={(r['panel'],r['trial']):r for r in read('moderators')}
models=read('models');fits=read('comparisons')
assert max(float(r['grid_error']) for r in models)<.0001
assert max(float(r[k] or 0) for r in models for k in ('beta_mc_sd_error','tau_mc_sd_error'))<.05
for r in fits:
 assert int(r['signal'])==int(float(r['delta'])<=-5 and float(r['lower'])*float(r['upper'])>0 and float(r['tau1'])<float(r['tau0']))
for m in [r for r in models if r['prior_multiplier']=='1' and r['model'] in ['year','uc_mean','age','female']]:
 p=m['panel'];v=m['model'];s=dict(zip('ABCDEF',[1,1,2,50,5,5]))[p]
 div=10 if v in ['year','age','female'] else dict(zip('ABCDEF',[10,1000,1,50,5,5]))[p]
 a=[r for r in raw if r['panel']==p and r['trial'] in m['trial_ids'].split()]
 labels,D,y,V,H=components(a);z={r['trial']:float(cov[p,r['trial']][v])/div for r in a}
 mu=np.mean(list(z.values()));sd=np.std(list(z.values()))
 X=np.c_[D[:,1:],-D[:,0]*np.array([(z[r['trial']]-mu)/sd for r in a])]
 P=np.diag([(10*s)**2]*(X.shape[1]-1)+[(5*s)**2])
 def f(t):
  S=V+t*t*H;R=S+X@P@X.T;A=P@X.T@np.linalg.inv(R);b=A@y;C=P-A@X@P
  w=np.exp(-.5*(np.linalg.slogdet(R)[1]+y@np.linalg.solve(R,y)+(t/s)**2))
  return w*np.array([1,t,b[-1]/sd]+[ndtr((float(m[k])*sd-b[-1])/np.sqrt(C[-1,-1])) for k in ['lower','upper']])
 a,_=quad_vec(f,0,12*s,epsabs=0,epsrel=1e-8)
 np.testing.assert_allclose(a[1:]/a[0],[float(m['tau']),float(m['beta']),.025,.975],atol=1e-5,rtol=1e-5)
print('Independent integration, grid, sampling and criterion checks passed.')
