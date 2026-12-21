"""Capture of the facade model's top-20% units (64 of 320, share >= 60 dB at 4 m, D) when candidates are chosen by
simple indicators instead of the national model: population density, census road density, vehicle-km per km2 (all per km2 of populated
area, from ~/thresholds/res/urban_form_outcomes.csv), and the near-road share (which uses the facade model's own building allocation, so it is
not an independent screening tool). Ties ordered by population (larger first), as in capture_candidates.py.
usage: screening_indicators.py <out dir>"""
import pandas as pd, numpy as np, sys, os, os.path
OUT=sys.argv[1]; os.makedirs(OUT,exist_ok=True)
Z=np.load(os.path.expanduser('~/thresholds/unit_curves.npz')); units=Z['units']; VV=list(Z['variants']); ED=Z['ED']; ACC=Z['acc']; TOT=Z['tot']; iv={v:i for i,v in enumerate(VV)}
U=pd.read_csv(os.path.expanduser('~/results/plateauX/unit_values.csv'),dtype={'city':str,'muni':str})
U=U[U.main&(U.upop>=1000)].set_index('muni'); ui={m:i for i,m in enumerate(units)}; sel=np.array([ui[m] for m in U.index]); upop=U.upop.values
F=pd.read_csv(os.path.expanduser('~/thresholds/res/urban_form_outcomes.csv'),dtype={'muni':str}).set_index('muni').reindex(U.index)
n=len(sel); k=int(round(0.2*n)); order=lambda x: np.lexsort((-upop,-x)); ti=lambda t: int(np.argmin(np.abs(ED-t)))
rows=[]
for t in (55,60,65):
    j=ti(t); sh={v:np.array([ACC[s,iv[v],j]/TOT[s,iv[v]] for s in sel]) for v in VV}
    T=set(order(sh['D'])[:k])
    ind={'national model':sh['A'],'population density':F.dens.values,'road density':F.roaddens.values,'vehicle-km per km2':F.vkt.values,'near-road share':F.nearroad.values}
    for name,x in ind.items():
        o=order(np.nan_to_num(x,nan=-1e9))
        for p in (20,30,40):
            m=int(round(p/100*n)); rows.append({'threshold':t,'indicator':name,'candidates_pct':p,'captured':len(T&set(o[:m])),'capture_rate':len(T&set(o[:m]))/k})
R=pd.DataFrame(rows); R.to_csv(f'{OUT}/screening_indicators.csv',index=False)
print(R.pivot_table(index=['threshold','indicator'],columns='candidates_pct',values='capture_rate',sort=False).round(3).to_string())
