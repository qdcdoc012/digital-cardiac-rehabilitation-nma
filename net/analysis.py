"""GLS network diagnostics. Run from this directory. Each study contributes k−1 linearly independent contrasts; off-diagonal sampling covariance is shared within each block."""
import numpy as np, pandas as pd, itertools as it, math
from scipy.stats import norm,chi2,t
from collections import defaultdict
from scipy.linalg import block_diag
z=norm.ppf(.975)
def system(data,tau2):
    trts=sorted(set(data.arm)|set(data.base),key=lambda a:(a=='UC',a))
    p=len(trts); I=dict(zip(trts,np.eye(p)));blocks=[];X=[];Y=[];dlabels=[];trials=[]
    for id,d in data.groupby('study',sort=False):
        k=len(d); assert d.base.nunique()==1 and d.arm.nunique()==k
        S=np.full((k,k),float(d.shared.iloc[0])+tau2/2)
        np.fill_diagonal(S,d.variance+tau2)
        assert np.min(np.linalg.eigvalsh(S))>0
        B=np.stack([I[a]-I[b] for a,b in zip(d.arm,d.base)])
        y=d.y.values
        design=tuple(x for x in trts if x in set(d.arm)|set(d.base))
        dlabels.extend([design]*k)
        trials.append((id,design,B,S,y))
        blocks.append(S);X.extend(B);Y.extend(y)
    X=np.array(X);Y=np.array(Y);S=block_diag(*blocks);W=np.linalg.inv(S)
    G=np.linalg.pinv(X.T@W@X);b=G@X.T@W@Y
    Z=np.column_stack([X*np.array([di==h for di in dlabels])[:,None] for h in sorted(set(dlabels))])
    def residual(A):
        e=Y-A@np.linalg.pinv(A.T@W@A)@A.T@W@Y
        return float(e@W@e),len(Y)-np.linalg.matrix_rank(A)
    Q,df=residual(X);Qw,dfw=residual(Z);db=df-dfw
    return dict(trts=trts,I=I,studies=trials,X=X,b=b,G=G,Q=Q,df=df,Qw=Qw,dfw=dfw,Qb=max(0,Q-Qw),db=db,pb=chi2.sf(max(0,Q-Qw),db) if db else np.nan)
def effect(m,a,b):
    if a not in m['trts'] or b not in m['trts']:return np.nan,np.nan
    v=m['I'][a]-m['I'][b];X=m['X']
    if np.linalg.matrix_rank(np.vstack([X,v]))!=np.linalg.matrix_rank(X):return np.nan,np.nan
    return float(v@m['b']),math.sqrt(v@m['G']@v)
def direct_effects(m,a,b):
    v=m['I'][a]-m['I'][b];rows=[]
    for id,design,B,S,y in m['studies']:
        if not (a in design and b in design):continue
        w=v@np.linalg.pinv(B)
        rows.append((id,float(w@y),float(w@S@w)))
    return pd.DataFrame(rows,columns=['study','y','var'])
def conductance(m):
    edges=defaultdict(dict)
    for id,design,B,S,y in m['studies']:
        L=B.T@np.linalg.inv(S)@B
        for a,b in it.combinations(design,2):
            c=-m['I'][a]@L@m['I'][b]
            assert c>=-1e-8,(id,a,b,c)
            if c>1e-10:edges[a,b][id]=c
    return edges
def contributions(m,edges,a,b):
    # Unit current on the adjusted network. Path probability is proportional to outgoing flow at each vertex. Split each complete path equally among its edges.
    V=m['G']@(m['I'][a]-m['I'][b]);arcs=defaultdict(list)
    for (x,y),w in edges.items():
        f=sum(w.values())*(m['I'][x]-m['I'][y])@V
        if abs(f)>1e-9:arcs[x if f>0 else y].append((y if f>0 else x,abs(f),(x,y)))
    ec=defaultdict(float);sc=defaultdict(float)
    def walk(u,path,prob):
        if u==b:
            for edge in path:ec[edge]+=prob/len(path)
            return
        assert arcs[u]
        total=sum(f for _,f,_ in arcs[u])
        for v,f,edge in arcs[u]:walk(v,path+[edge],prob*f/total)
    walk(a,[],1.)
    for edge,c in ec.items():
        w=edges[edge]
        for id,h in w.items():sc[id]+=c*h/sum(w.values())
    assert abs(sum(sc.values())-1)<1e-7
    return ec,sc,V
def analyse(data):
    out=defaultdict(list)
    for outcome,d in data.groupby('outcome',sort=False):
        tau=d.tau.iloc[0];fe=system(d,0.);m=system(d,tau*tau);edges=conductance(m)
        assert len(m['trts'])-1==np.linalg.matrix_rank(m['X'])
        Q,df=fe['Q'],fe['df'];p=len(m['trts']);df_pi=len(d)-p
        out['global'].append(dict(outcome=outcome,k=d.study.nunique(),nodes=p,edges=len(edges),tau=tau,tau2=tau*tau,Q=Q,df=df,I2=100*max(0,1-df/Q),Q_within=fe['Qw'],df_within=fe['dfw'],p_within=chi2.sf(fe['Qw'],fe['dfw']) if fe['dfw'] else np.nan,Q_between=fe['Qb'],df_between=fe['db'],p_between=fe['pb'],Q_between_RE=m['Qb'],p_between_RE=m['pb'],pi_df=df_pi))
        for a,b in it.combinations(m['trts'],2):
            k=dict(outcome=outcome,a=a,b=b);y,se=effect(m,a,b)
            pi=t.ppf(.975,df_pi)*math.hypot(se,tau) if df_pi>0 else np.nan
            de=direct_effects(m,a,b);fe_de=direct_effects(fe,a,b)
            direct=direct_se=indirect=indirect_se=split_diff=split_se=split_p=Qd=I2d=pdval=np.nan
            if len(de):
                w=1/de['var'];direct=np.average(de.y,weights=w);direct_se=1/np.sqrt(w.sum())
                if len(de)>1:
                    w0=1/fe_de['var'];Qd=np.sum(w0*(fe_de.y-np.average(fe_de.y,weights=w0))**2)
                    I2d=100*max(0,1-(len(de)-1)/Qd) if Qd else 0.
                    pdval=chi2.sf(Qd,len(de)-1)
                for row in fe_de.itertuples(index=False):out['direct_trials'].append(dict(**k,study=row.study,y=row.y,se=np.sqrt(row.var)))
                di=d[~d.study.isin(de.study)]
                if len(di):indirect,indirect_se=effect(system(di,tau*tau),a,b)
                if np.isfinite(indirect):
                    split_diff=direct-indirect;split_se=math.hypot(direct_se,indirect_se)
                    split_p=2*norm.sf(abs(split_diff/split_se))
            else:indirect,indirect_se=y,se
            loo_indirect,loo_se,loo_p=indirect,indirect_se,split_p
            if len(de):
                indirect=indirect_se=split_diff=split_se=split_p=np.nan
                q=1/se**2-1/direct_se**2
                if q*se**2>1e-9:
                    indirect=(y/se**2-direct/direct_se**2)/q
                    indirect_se=1/np.sqrt(q)
                    split_diff=direct-indirect;split_se=math.hypot(direct_se,indirect_se)
                    split_p=2*norm.sf(abs(split_diff/split_se))
            pn=z*math.hypot(se,tau)
            out['contrasts'].append(dict(**k,estimate=y,se=se,lower=y-z*se,upper=y+z*se,pi_lower=y-pi,pi_upper=y+pi,k_direct=len(de),direct=direct,direct_se=direct_se,indirect=indirect,indirect_se=indirect_se,split_diff=split_diff,split_se=split_se,split_p=split_p,loo_indirect=loo_indirect,loo_se=loo_se,loo_p=loo_p,pi_normal_lower=y-pn,pi_normal_upper=y+pn,Q_direct=Qd,I2_direct=I2d,p_direct_heterogeneity=pdval))
            ec,sc,V=contributions(m,edges,a,b)
            for edge,w in ec.items():out['edges'].append(dict(**k,edge_a=edge[0],edge_b=edge[1],weight=w,sign=int(np.sign((m["I"][edge[0]]-m["I"][edge[1]])@V))))
            for id,w in sc.items():out['contributions'].append(dict(**k,study=id,weight=w))
    for key,rows in out.items():pd.DataFrame(rows).to_csv(key+'.csv',index=False)
if __name__=='__main__':analyse(pd.read_csv('input.csv',keep_default_na=False))
