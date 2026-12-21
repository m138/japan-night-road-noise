"""Municipal shares under the alternative allocations among facades, compared with the national model.
Input: unit_alloc.csv (allocation.py), ~/thresholds/unit_curves.npz. 320 units (main cities, population >= 1000).
Spearman rho with the national model (A), and the number of each variant's top-20% units (64) included in the national model's top 20/30/40%.
usage: allocation_rank.py <dir with unit_alloc.csv>"""
import pandas as pd, numpy as np, sys, os
from scipy.stats import spearmanr
D=sys.argv[1]
Z=np.load(os.path.expanduser('~/thresholds/unit_curves.npz')); units=Z['units']; VV=list(Z['variants']); ED=Z['ED']; iv={v:i for i,v in enumerate(VV)}; ti=lambda t:int(np.argmin(np.abs(ED-t)))
U=pd.read_csv(os.path.expanduser('~/results/plateauX/unit_values.csv'),dtype={'city':str,'muni':str}); U=U[U.main&(U.upop>=1000)].set_index('muni')
ui={m:i for i,m in enumerate(units)}; sel=np.array([ui[m] for m in U.index]); upop=U.upop.values; n=len(sel); k=int(round(0.2*n)); order=lambda x: np.lexsort((-upop,-x))
X=pd.read_csv(f'{D}/unit_alloc.csv',dtype={'muni':str,'city':str})
rows=[]
for t in (55,60,65):
    a=Z['acc'][sel,iv['A'],ti(t)]/Z['tot'][sel,iv['A']]; dpub=Z['acc'][sel,iv['D'],ti(t)]/Z['tot'][sel,iv['D']]; oa=order(a)
    for v in ['D','D1','D2','D1_apt','D2_apt']:
        x=X[X.variant==v].set_index('muni'); p=(x[f'n{t}']/x['pop']).reindex(U.index).values
        if np.isnan(p).any(): print('missing units',v,int(np.isnan(p).sum()))
        p=np.nan_to_num(p); T=set(order(p)[:k]); r={'threshold':t,'variant':v,'rho_A':spearmanr(a,p)[0],'rho_Dpub':spearmanr(dpub,p)[0]}
        for q in (20,30,40): r[f'cap{q}']=len(T&set(oa[:int(round(q/100*n))]))
        rows.append(r)
R=pd.DataFrame(rows); R.to_csv(f'{D}/allocation_ranking.csv',index=False); print(R.round(3).to_string())
