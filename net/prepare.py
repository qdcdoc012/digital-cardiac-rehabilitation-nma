import pandas as pd
d=pd.read_csv('../primary/effects.csv');s=pd.read_csv('../primary/networks.csv').query("model=='all'")
codes=dict(zip('ABCDEF',['QoL','PA','MET','6MWD','VO2peak','VO2max']))
pd.DataFrame(dict(outcome=d.panel.map(codes),study=d.trial,arm=d.arm,base=d.control,y=d.effect,variance=d.se**2,shared=d.cov_shared,tau=d.panel.map(s.set_index('panel').tau))).to_csv('input.csv',index=False)
