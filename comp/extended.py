"""Extra component analyses. Execute after cnma.py and profile_fit.py."""
import cnma as c
import numpy as np
from itertools import combinations
from scipy.stats import chi2, norm
from collections import defaultdict

# Classification for the channel split. Both X01 arms share the same messaging intervention.
MSG=set('X01 X03 X05 N13 N15 N25 N27 N30 N31 N32 N35 R04696'.split())
MIX=set('N25 N31 N35'.split())

def prepare(panel,mode='main'):
    data=[r for r in c.rows if r['panel']==panel]
    def arm(r,k):
        a=c.code(c.lookup[r['trial'],r[k]],'main')
        if mode.startswith('split') and 'SMT' in a:
            channel='MSG' if r['trial'] in (MSG if mode=='split' else MSG-MIX) else 'TEL'
            a=(a-{'SMT'})|{channel}
        return a
    if mode=='balanced_SC':
        unbal={r['trial'] for r in data if 'SC' in arm(r,'arm')^arm(r,'control')}
        data=[r for r in data if r['trial'] not in unbal]
    profs=[(arm(r,'arm'),arm(r,'control')) for r in data]
    y=np.array([float(r['effect']) for r in data]);V=np.diag([float(r['se'])**2 for r in data]);H=np.eye(len(y))
    tri=defaultdict(set)
    for r,(a,b) in zip(data,profs):tri[r['trial']].update([a,b])
    for i,j in combinations(range(len(y)),2):
        if data[i]['trial']==data[j]['trial']:
            V[i,j]=V[j,i]=float(data[i]['cov_shared']);H[i,j]=H[j,i]=.5
    lev=sorted(set.union(*tri.values()),key=lambda a:tuple(sorted(a)))
    D=np.array([[int(a==u)-int(b==u) for u in lev] for a,b in profs],float)
    terms=[z for z in c.codes+['MSG','TEL'] if any(z in a for a in lev)]
    def X(names):return D@np.array([[c.value(a,t) for t in names] for a in lev])
    return tri,y,V,H,D,terms,X

tests=[];supp=[];direct=[];sensitivity=[]
for panel in 'ABCDEF':
    tri,y,V,H,D,terms,X=prepare(panel);q0=c.gls(D,y,V)[2]
    for name in terms:
        ds=[t for t,z in tri.items() if any(a^b=={name} for a,b in combinations(z,2))]
        direct.append(dict(panel=panel,component=name,isolated=len(ds),ids=' '.join(ds)))
    fits={}
    for n in [0,1,2]:
        for it in combinations(c.candidates,n):
            names=terms+list(it);M=X(names);rank=c.rank(M)
            if rank!=c.rank(X(terms))+n:continue
            q=c.gls(M,y,V)[2];df=len(y)-rank;dd=c.rank(D)-rank;dq=max(0.,q-q0)
            t=c.reml(M,y,V,H,True);b,C,_=c.gls(M,y,V+t*H)
            model=' + '.join(it) or 'additive';gain=max(0,fits[()]['Q']-q) if n else 0
            parent=min(it,key=lambda x:fits[(x,)]['Q']) if n==2 else None
            gp=max(0.,fits[(parent,)]['Q']-q) if parent else 0
            d=dict(panel=panel,model=model,terms=n,Q=q,df=df,tau2=t,I2=100*max(0,1-df/q),deltaQ=dq,deltaDF=dd,p_add=c.pchi(dq,dd),cutoff=c.pchi(2*dd,dd),gain_vs_add=gain,p_gain=c.pchi(gain,n),parent=parent or '',gain_parent=gp if parent else '',p_parent=c.pchi(gp,1) if parent else '',fit_status=('untestable' if dd==0 else 'compatible' if dq<=2*dd else 'lack of fit'))
            fits[it]=d;tests.append(d)
            for j,name in enumerate(names):
                supp.append(dict(panel=panel,model=model,term=name,**c.estimate(M,b,C,np.eye(len(names))[j])))
            if n==0:
                for r in c.read('effects'):
                    if r['panel']==panel:
                        j=names.index(r['component'])
                        assert np.isclose(b[j],float(r['effect'])) and np.isclose(C[j,j],float(r['se'])**2)
    for mode in ['split','split_mixed_to_TEL','balanced_SC']:
        tri,y,V,H,D,terms,X=prepare(panel,mode)
        M=X(terms);df=len(y)-c.rank(M);t=c.reml(M,y,V,H,True);b,C,_=c.gls(M,y,V+t*H)
        dd=c.rank(D)-c.rank(M);dq=max(0.,c.gls(M,y,V)[2]-c.gls(D,y,V)[2])
        for term in terms+(['MSG vs TEL'] if {'MSG','TEL'}<=set(terms) else []):
            v=np.array([(int(z=='MSG')-int(z=='TEL')) if term=='MSG vs TEL' else int(z==term) for z in terms])
            sensitivity.append(dict(panel=panel,scenario=mode,trials=len(tri),profiles=D.shape[1],df=df,tau2=t if df else '',deltaQ=dq,deltaDF=dd,p_add=c.pchi(dq,dd),fit_status=('untestable' if dd==0 else 'compatible' if dq<=2*dd else 'lack of fit'),component=term,**c.estimate(M,b,C,v)))
for key,rows in [('extended_model_tests',tests),('interaction_coefficients',supp),('isolated_trials',direct),('channel_and_supervision',sensitivity)]:c.write(key,rows)
