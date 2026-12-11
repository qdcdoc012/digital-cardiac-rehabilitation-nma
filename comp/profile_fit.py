"""Compare observed intervention profiles within their own connected network."""
from cnma import *
def run():
 out=[]
 for s in read('summary'):
  panel=s['panel'];r=[t for t in read('design') if t['panel']==panel]
  pairs=[(t['profile1'],t['profile0']) for t in r];lv=sorted({v for pair in pairs for v in pair})
  M=np.array([[int(a==x)-int(b==x) for x in lv] for a,b in pairs],float)
  V=np.diag([float(t['se'])**2 for t in r]);H=np.eye(len(r));y=np.array([float(t['effect']) for t in r])
  for i,j in combinations(range(len(r)),2):
   if r[i]['trial']==r[j]['trial']:
    V[i,j]=V[j,i]=float(r[i]['cov_shared']);H[i,j]=H[j,i]=.5
  assert abs(gls(M,y,V)[2]-float(s['Q_standard']))<1e-7
  beta,C,_=gls(M,y,V+float(s['tau_standard'])**2*H)
  groups=[{x} for x in lv]
  for a,b in pairs:
   g=next(x for x in groups if a in x);h=next(x for x in groups if b in x)
   if g!=h:g.update(h);groups.remove(h)
  assert len(groups)==int(s['net_parts'])
  for j,g in enumerate(sorted(groups,key=lambda x:('Base' not in x,sorted(x)))):
   ref=next((t for t in ['Base','SC'] if t in g),sorted(g)[0])
   for x in sorted(g-{ref}):
    v=np.array([int(z==x)-int(z==ref) for z in lv]);est=estimate(M,beta,C,v)
    assert est['estimable']
    out.append(dict(panel=panel,network=j+1,profile=x,reference=ref,unit=s['unit'],**est,tau=s['tau_standard'],direct_trials=len({t['trial'] for pair,t in zip(pairs,r) if set(pair)=={x,ref}})))
 assert len(out)==sum(int(s['rank_standard']) for s in read('summary'))
 write('profile_effects',out)
if __name__=='__main__':run()
