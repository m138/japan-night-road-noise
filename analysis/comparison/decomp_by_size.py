"""Stepwise decomposition A/B/B2/C/D by size class of unit, 320 units of the 194 main cities."""
import os
import pandas as pd, numpy as np
U=pd.read_csv(os.path.expanduser('~/results/plateauX/unit_values.csv'),dtype={'city':str,'muni':str})
U=U[U.main&(U.upop>=1000)][['muni','cls']]
R=pd.read_csv(os.path.expanduser('~/stepwise/res/decomp_units_raw.csv'),dtype={'muni':str,'city':str})
R=R.merge(U,on='muni')
print('units',R.muni.nunique())
rows=[]
for cl in ['ward','city200k','city50k','small','all']:
    X=R if cl=='all' else R[R.cls==cl]
    r={'cls':cl,'units':X.muni.nunique()}
    for v,g in X.groupby('variant'):
        for t in (55,60,65): r[f'{v}_p{t}']=g[f'w{t}'].sum()/g.w.sum()*100
    P=X.pivot_table(index='muni',columns='variant',values=['w','w60']); p60=P['w60']/P['w']
    for v in ['B','B2','C','D']: r[f'rho_{v}']=p60['A'].corr(p60[v],method='spearman')
    rows.append(r)
O=pd.DataFrame(rows); pd.set_option('display.width',250); print(O.round(2).to_string()); O.to_csv(os.path.expanduser('~/stepwise/res/decomp_by_size.csv'),index=False)
