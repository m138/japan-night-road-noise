"""Share of residential buildings, facade receivers and population held by the national model's top-30% candidates (60 dB, 320 units)."""
import pandas as pd, numpy as np, glob, os
Z=np.load(os.path.expanduser('~/thresholds/unit_curves.npz')); units=Z['units']; VV=list(Z['variants']); ED=Z['ED']; ACC=Z['acc']; TOT=Z['tot']; iv={v:i for i,v in enumerate(VV)}
U=pd.read_csv(os.path.expanduser('~/results/plateauX/unit_values.csv'),dtype={'city':str,'muni':str})
U=U[U.main&(U.upop>=1000)].set_index('muni'); ui={m:i for i,m in enumerate(units)}; sel=np.array([ui[m] for m in U.index]); upop=U.upop.values
n=len(sel); order=lambda x: np.lexsort((-upop,-x)); j=int(np.argmin(np.abs(ED-60)))
shA=np.array([ACC[s,iv['A'],j]/TOT[s,iv['A']] for s in sel])
cand=set(U.index[order(shA)[:int(round(0.3*n))]])
rows=[]
for f in sorted(glob.glob(os.path.expanduser('~/stepwise/decomp/*_bld.parquet'))):
    d=pd.read_parquet(f,columns=['KEY_CODE','pop','rec'])
    d['muni']=d.KEY_CODE.str[:5]
    g=d.groupby('muni').agg(bld=('pop','size'),rec=('rec','sum'),pop=('pop','sum')).reset_index()
    rows.append(g)
G=pd.concat(rows).groupby('muni').sum()
G=G[G.index.isin(U.index)]
print('units matched',len(G),'of',n)
G['cand']=G.index.isin(cand)
tot=G[['bld','rec','pop']].sum(); c=G[G.cand][['bld','rec','pop']].sum()
print('candidates',G.cand.sum()); print((c/tot).round(3))
