"""Compute the six domain judgements and a single confidence rating per comparison."""
from model import pd,np,df,pairs,O,M
import re
D=pd.read_csv('../net/direct_trials.csv')
C=pd.read_csv('../net/contributions.csv')
E=pd.read_csv('../net/edges.csv')
G=pd.read_csv('../net/global.csv').set_index('outcome')
P=pd.read_csv('population.csv').set_index('trial')
keys=['outcome','a','b']
U=pd.read_csv('small_study1.csv').set_index(keys)
risk={(r.outcome,r.trial):'LSH'.index(r.risk) for r in df.itertuples()}
av=pd.read_csv('available_outcomes.csv')
assert set(map(tuple,av[av.status=='continuous'][['outcome','trial']].values))==set(risk) and len(risk)==110
status=dict(zip(zip(av.trial,av.outcome),av.status))
pd.DataFrame([[t,o,status.get((t,o),'no eligible continuous result in synthesis')] for t in P.index for o in O],columns=['trial','outcome','availability']).to_csv('availability_audit.csv',index=False)
domain=set('N01 N06 N07 N08 N11 N12 N19 N30 N31 N32 N36 N37 N39 N45 R04775 R05889 X04'.split())
measurement={('MET','N30'):'Reported exercise capacity analysed in METs after review of the source label',('PA','N18'):'Study-specific physical activity measure',('QoL','R05724'):'Summed EQ-5D dimension scores used for quality of life'}
def indirect(o,t):
 pop=P.loc[t,'population'];reasons=[]
 if re.search('diabetes|anxiety|depress|low mood|age ≥|intensive care|Low-risk|no centre-based|^CAD$',pop,re.I):
  reasons.append('Restricted population or setting, or broad coronary disease classification')
 if o=='QoL' and t in domain:reasons.append('Physical or general health domain used for overall quality of life')
 if (o,t) in measurement:reasons.append(measurement[o,t])
 return int(bool(reasons)),'. '.join(reasons) or 'No additional concern'
trial=df[['outcome','trial','measure','risk']].drop_duplicates(['outcome','trial']).copy()
trial[['indirectness','reason']]=[indirect(o,t) for o,t in trial[['outcome','trial']].values]
trial.merge(P.reset_index(),on='trial').to_csv('applicability.csv',index=False)
def level(ro,rp,di,im,he,ic):
 a=[ro,rp,max(di,ic),max(im,he)];m=a.count(2);s=a.count(1)
 return 3 if m>=2 or (m==1 and s>=2) else 2 if m or s==4 else 1 if s else 0
def region(l,h,m):
 return np.array([l< -m,l<=m and h>=-m,h>m])
def clinical(r,m):
 ci=region(r.lower,r.upper,m)
 l,h=(r.pi_normal_lower,r.pi_normal_upper) if pd.isna(r.pi_lower) else (r.pi_lower,r.pi_upper)
 pi=region(l,h,m);assert (pi|~ci).all()
 if pd.notna(r.split_p):
  if r.split_p>=.1:ic=0
  else:
   n=sum(region(r.direct-1.96*r.direct_se,r.direct+1.96*r.direct_se,m)&region(r.indirect-1.96*r.indirect_se,r.indirect+1.96*r.indirect_se,m))
   ic=2 if n<=1 else 1 if n==2 else 0
 else:
  p=G.loc[r.outcome,'p_between_RE'];ic=2 if not np.isfinite(p) or p<.05 else 1 if p<.1 else 0
 return int(ci.sum()-1),int(pi.sum()-1) if (pi & ~ci).any() else 0,ic
W={k:v for k,v in C.groupby(keys)};H={k:v for k,v in E.groupby(keys)}
num=D.groupby(keys).study.nunique().to_dict();den=D.groupby(['a','b']).study.nunique().to_dict()
def flags(o,a,b):
 N=den.get((a,b),0);k=num.get((o,a,b),0);assert k<=N
 return N,k,N>0 and k/N<(.5 if o=='QoL' else .25),o=='QoL' and b=='UC' and a in ['SMT','SMT+UC']
def rb(r):
 o,a,b=r.outcome,r.a,r.b;N,k,under,fun=flags(o,a,b);assert k==r.k_direct
 left=right=amb=0
 for z in H[o,a,b].itertuples():
  if not any(flags(o,z.edge_a,z.edge_b)[2:]):continue
  if z.edge_b!='UC':amb+=z.weight
  elif z.sign>0:left+=z.weight
  elif z.sign<0:right+=z.weight
  else:amb+=z.weight
 weight=left+right+amb;s=int(U.loc[(o,a,b),'nflag'])
 return dict(whole=N,available=k,coverage=k/N if N else np.nan,under=under,funnel=fun,contrib_a=left,contrib_b=right,unclear_contrib=amb,flagged_weight=weight,NMRflag=s,reporting=max(s,int(weight>=.15-1e-10 or (under and k==0) or fun)))
out=[]
for r in pairs.itertuples():
 o=r.outcome;key=o,r.a,r.b;m=M[o];v=W[key];w=v.weight.to_numpy();assert np.isclose(w.sum(),1)
 rx=np.bincount([risk[o,t] for t in v.study],weights=w,minlength=3)
 ix=np.bincount([indirect(o,t)[0] for t in v.study],weights=w,minlength=3)
 ro,di=[int(np.floor(g@[0,1,2]+.5000000001)) for g in [rx,ix]]
 im,he,ic=clinical(r,m);a=rb(r)
 ev='Mixed evidence' if pd.notna(r.split_p) else 'Direct evidence' if r.k_direct else 'Indirect evidence'
 x=dict(**r._asdict(),**a,evidence=ev,ref_margin=m,high_rob_weight=rx[2],applicability_weight=ix[1],within=ro,indirectness=di,imprecision=im,heterogeneity=he,incoherence=ic,grade=level(ro,a['reporting'],di,im,he,ic))
 out.append(x)
t=pd.DataFrame(out);assert len(t)==158 and sum(t.b=='UC')==39 and sum(t.k_direct)==len(D)
t.to_csv('certainty.csv',index=False)
print(pd.crosstab(t.outcome,t.grade))
