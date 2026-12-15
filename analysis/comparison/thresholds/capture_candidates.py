"""how many of the facade model's top-20% units (64 of 320) are captured when the national model's top p% are taken as candidates.
Shares at or above 55/60/65 dB; reference = facade model at 4 m (D) or per floor (F). Ties ordered by population (larger first), as in analyze_curves.py.
usage: capture_candidates.py <unit_curves.npz> <out csv>"""
import os
import pandas as pd, numpy as np, sys
NZ,OUT=sys.argv[1:3]
Z=np.load(NZ); units=Z['units']; VV=list(Z['variants']); ED=Z['ED']; ACC=Z['acc']; TOT=Z['tot']; iv={v:i for i,v in enumerate(VV)}
U=pd.read_csv(os.path.expanduser('~/results/plateauX/unit_values.csv'),dtype={'city':str,'muni':str})
U=U[U.main&(U.upop>=1000)].set_index('muni'); ui={m:i for i,m in enumerate(units)}; sel=np.array([ui[m] for m in U.index]); upop=U.upop.values
n=len(sel); k=int(round(0.2*n)); order=lambda x: np.lexsort((-upop,-x)); ti=lambda t: int(np.argmin(np.abs(ED-t)))
rows=[]
for t in (55,60,65):
    j=ti(t); sh={v:np.array([ACC[s,iv[v],j]/TOT[s,iv[v]] for s in sel]) for v in VV}
    posA=np.empty(n,int); posA[order(sh['A'])]=np.arange(n)
    for ref in ('D','F'):
        T=order(sh[ref])[:k]; need=np.sort(posA[T])+1
        for p in (20,25,30,35,40,50):
            m=int(round(p/100*n)); c=int((need<=m).sum())
            rows.append({'threshold':t,'reference':ref,'candidates_pct':p,'candidates':m,'captured':c,'capture_rate':c/k,
                         'rank_for_90pct':need[int(np.ceil(0.9*k))-1],'rank_for_all':need[-1],'A_zero':int((sh['A']==0).sum()),'ref_zero':int((sh[ref]==0).sum())})
R=pd.DataFrame(rows); R.to_csv(OUT,index=False)
print(R.pivot_table(index=['reference','candidates_pct'],columns='threshold',values='capture_rate').round(3))
