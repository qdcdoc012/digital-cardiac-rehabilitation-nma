import numpy as np,pandas as pd
c=pd.read_csv('contrasts.csv');p=pd.read_csv('../primary/pairwise.csv').query("model=='all'")
c['panel']=c.outcome.map(dict(zip(['QoL','PA','MET','6MWD','VO2peak','VO2max'],'ABCDEF')))
x=c.merge(p,left_on=['panel','a','b'],right_on=['panel','treatment','comparator'],validate='one_to_one')
assert len(x)==len(c)==158
for k,j in [('estimate','effect'),('se_x','se_y')]:np.testing.assert_allclose(x[k],x[j],atol=1.e-8,rtol=1.e-7)
assert (x.k_direct==x.direct_y).all()
for f in ['contributions','edges']:
 t=pd.read_csv(f+'.csv');s=t.groupby(['outcome','a','b']).weight.sum()
 assert len(s)==len(c) and (t.weight>=0).all()
 np.testing.assert_allclose(s,1,atol=1.e-9)
g=pd.read_csv('global.csv')
np.testing.assert_allclose(g.Q,g.Q_within+g.Q_between)
assert (g.df==g.df_within+g.df_between).all()
print('All checks passed.',len(c),'contrasts,',c.split_p.count(),'back-calculated splits,',c.loo_p.count(),'whole-trial splits.')
