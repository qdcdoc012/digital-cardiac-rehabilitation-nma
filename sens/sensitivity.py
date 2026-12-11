"""Run from the directory containing this script and source CSVs. Python 3, numpy, scipy and pandas."""
import os,sys,math,copy
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
import analysis as an
import pandas as pd,numpy as np
from scipy.special import ndtr
from itertools import combinations
raw=an.read('input');s1={r['id']:r for r in an.read('s1')};a=an.prep(raw)
arms=pd.read_csv('arms.csv');counts=pd.read_csv('counts.csv')
imb=set(arms.groupby('trial').SC.nunique().loc[lambda z:z>1].index)
MSG=set('X05 N13 N15 N25 N27 N30 N31 N32 N35 R04696'.split());mixed={'N25','N31','N35'}
def newname(node,tr,alt=False):
 return node.replace('SMT','MSG' if tr in (MSG-mixed if alt else MSG) else 'TEL')
arms['split']=arms.apply(lambda r:newname(r.node,r.trial),axis=1)
arms['split_alt']=arms.apply(lambda r:newname(r.node,r.trial,True),axis=1)
arms['SC_imbalance']=arms.trial.isin(imb);arms[['trial','arm_id','node','split','split_alt','SC','SC_imbalance','description','source']].to_csv('coding.csv',index=False)
def altrow(r,idx):
 x=s1['SA%02i'%idx];assert r['trial']==x['trial_id'];assert x['V6_comparator']==r['id'] or idx in (4,5,7,8,9)
 y=float(x['MD_benefit']);se=float(x['SE']);d=dict(r)
 if idx in (2,4,5,6,7,8,9,10):
  if idx==2:
   def beta(a,b):return 100*math.sqrt(a*b/((a+b)**2*(a+b+1)))
   n,m=60,60;sd1,sd0=beta(2.329629288567652,13.112657608835638),beta(4.29899843104542,10.2597354586539)
  elif idx==4:n,m,sd1,sd0=80,71,2.6,2.6
  else:
   sd1,sd0=[(3159,3159),(3365,3366),(153.2,151.3),(179.8,152.6),(.7,.8),(.6,.8)][idx-5]
   n,m=79,(75 if idx in (5,7,9) else 74)
  df=n+m-2;s=math.sqrt(((n-1)*sd1**2+(m-1)*sd0**2)/df);g=an.J(df)*y/s
  v=(an.J(df)*se/s)**2+g*g/(2*df) if idx==4 else (1/n+1/m+an.K(df)*g*g)
  y,se=g,math.sqrt(v)
 d.update(effect=y,se=se,id=x['id']);return d
subsc={'A':[2,9,10],'B':[4,5,6,7,8],'C':[22],'D':[16,17,18,19],'E':[12,13],'F':[20]}
sums=[];ranks=[];pairs=[];changes=[];sources=[]
for p in 'ABCDEF':
 b=[r for r in a if r['panel']==p]; us=set(r['trial'] for r in b)
 cases={'all':b,'no_high':[r for r in b if r['risk']!='H'],'balanced_SC':[r for r in b if r['trial'] not in imb]}
 for tag in ['split','split_alt']:
  cases[tag]=[dict(r,**{k:newname(r[k],r['trial'],tag=='split_alt') for k in ('arm','control')}) for r in b]
 if p in 'AB':
  for tag in ['sd80','sd120','V6contrast']+(['VRd'] if p=='A' else ['N26_62']):cases[tag]=[r for r in an.prep(raw,tag) if r['panel']==p]
  for tag,bad in [('no_SE_proxy',lambda r:r['scale_source']=='模型 SE 代理'),('restricted',lambda r:r['flag']=='1'),('omit_medians',lambda r:r['trial']==('N33' if p=='A' else 'N44')),('omit_medians_CardioFit',lambda r:r['trial'] in ('R04717','N33' if p=='A' else 'N44')),('combined',lambda r:r['flag']=='1' or r['risk']=='H' or r['trial'] in ('R04717','N33' if p=='A' else 'N44'))]:cases[tag]=[r for r in b if not bad(r)]
  if p=='A':cases['omit_EQsum']=[r for r in b if r['trial']!='R05724']
 if p=='C':cases['omit_N30']=[r for r in b if r['trial']!='N30']
 for idx in subsc[p]:
  key='SA%02i'%idx;t=s1[key]['trial_id'];assert t in us
  rows=[altrow(r,idx) if r['trial']==t else r for r in b];cases[key]=rows
  r=next(r for r in rows if r['trial']==t);changes.append(dict(panel=p,model=key,trial=t,arm=r['arm'],control=r['control'],effect=r['effect'],se=r['se']))
 for t in sorted(us):cases['omit:'+t]=[r for r in b if r['trial']!=t]
 for name,rows in cases.items():
  s,rr,_=an.fit(rows,name);ins,disc=an.conn(rows)
  ts=set(r['trial'] for r in ins)
  s.update(omitted=' '.join(sorted(us-set(r['trial'] for r in rows))),detached_trials=' '.join(sorted(set(r['trial'] for r in rows)-ts)),top=rr[0]['treatment'],top_pscore=rr[0]['Pscore'])
  sums.append(s);ranks.extend(rr)
  labels,D,y,V,H=an.components(ins);B,C,*_=an.gls(D[:,1:],y,V+float(s['tau2'] or 0)*H);B=np.r_[0,B];C=np.pad(C,((1,0),(1,0)))
  for i,j in combinations(range(len(labels)),2):
   m=B[j]-B[i];se=np.sqrt(C[i,i]+C[j,j]-2*C[i,j]);pairs.append(dict(panel=p,model=name,treatment=labels[j],comparator=labels[i],effect=m,se=se,lower=m-1.95996398454*se,upper=m+1.95996398454*se))
  for r in ins:sources.append(dict(panel=p,model=name,trial=r['trial'],record=r['id'],arm=r['arm'],control=r['control'],effect=r['effect'],se=r['se'],cov_shared=r['cov_shared']))
for k,t in [('models',sums),('estimates',ranks),('pairs',pairs),('substitutions',changes),('used',sources)]:pd.DataFrame(t).to_csv(k+'.csv',index=False)
d=pd.DataFrame(ranks);orig=pd.read_csv('rankings.csv');k=['model','panel','treatment'];chk=orig.merge(d,on=k,validate='one_to_one');assert len(chk)==len(orig);assert np.allclose(chk.effect_x,chk.effect_y,atol=1e-5);assert np.allclose(chk.Pscore_x,chk.Pscore_y,atol=1e-5)
s=pd.DataFrame(sums);print(s[~s.model.str.startswith('omit:')][['panel','model','trials','df','tau','top','top_pscore','disconnected']].to_string(index=False))
