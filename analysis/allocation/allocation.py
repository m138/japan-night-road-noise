"""Allocation of residents among the facade receivers of each building (4 m, with shielding).
D   : all residents of a building at its most exposed receiver (main facade model)
D1  : residents divided equally among the noisier half of the building's receivers (median split as in Directive (EU) 2021/1226:
      with an odd number the lowest receiver is left out first, i.e. floor(n/2) receivers, at least one)
D2  : residents divided among all receivers in proportion to the facade length each receiver represents
*_apt: D1 or D2 applied only to apartment buildings (use 412 or 414, or 4 floors or more);
       other buildings keep D
Per-receiver levels from shieldD.py (workD/<city>/tiles/*_rec.parquet); population from alloc/<city>_bldgA.parquet.
National model (A) for the same cities from ~/thresholds/unit_curves.npz. Crossover as in analyze_curves.py.
usage: allocation.py <out dir> city1 city2 ..."""
import pandas as pd, numpy as np, glob, os, sys
OUT=sys.argv[1]; CITIES=sys.argv[2:]; os.makedirs(OUT,exist_ok=True)
H=os.path.expanduser('~/plateau'); ED=np.round(np.arange(40,80.05,0.1),1)
Z=np.load(os.path.expanduser('~/thresholds/unit_curves.npz')); ucity=Z['city']; VV=list(Z['variants']); iv={v:i for i,v in enumerate(VV)}; assert np.allclose(Z['ED'],ED)
def curve(L,w): # share of population at or above each threshold
    o=np.argsort(L); Ls=L[o]; cw=np.cumsum(w[o][::-1])[::-1]; i=np.searchsorted(Ls,ED-1e-9); return np.where(i<len(Ls),cw[np.minimum(i,len(Ls)-1)],0.0)
def cross(a,d,lo=45,hi=70,floor=0.005):
    s=a-d; ok=(np.maximum(a,d)>=floor)&(ED>=lo)&(ED<=hi)
    for i in range(1,len(ED)):
        if ok[i] and ok[i-1] and s[i-1]>0 and s[i]<=0: return ED[i-1]+0.1*s[i-1]/(s[i-1]-s[i])
    return np.nan
V=['D','D1','D2','D1_apt','D2_apt']; acc={c:{v:np.zeros(len(ED)) for v in V} for c in CITIES}; tot={}; info=[]; unit_rows=[]
for c in CITIES:
    R=pd.concat([pd.read_parquet(f) for f in glob.glob(f'{H}/workD/{c}/tiles/*_rec.parquet')],ignore_index=True)
    B=pd.read_parquet(f'{H}/alloc/{c}_bldgA.parquet',columns=['gid','usage','nf','pop','rec','KEY_CODE']); B=B[(B.rec==1)&(B['pop']>0)]
    u=B.usage.astype(str).str.strip().str.replace('.0','',regex=False); apt=u.isin(['412','414'])|(B.nf.fillna(1)>=4); B=B.assign(apt=apt.values)
    R=R.merge(B[['gid','pop','apt','KEY_CODE']],on='gid',how='inner'); R['muni']=R.KEY_CODE.astype(str).str[:5]
    R=R.sort_values(['gid','L1'],ascending=[True,False]); g=R.groupby('gid',sort=False)
    n=g.L1.transform('size'); k=np.maximum(np.floor(n/2),1); rk=g.cumcount()+1
    w_max=np.where(rk==1,R['pop'],0.0); w_half=np.where(rk<=k,R['pop']/k,0.0); w_len=R['pop']*R['len']/g['len'].transform('sum')
    a=R.apt.values
    W={'D':w_max,'D1':w_half,'D2':w_len,'D1_apt':np.where(a,w_half,w_max),'D2_apt':np.where(a,w_len,w_max)}
    L=R.L1.values.astype(float)
    for v in V: acc[c][v]=curve(L,np.asarray(W[v],float))
    mu=R.muni.values
    for v in V:
        w=np.asarray(W[v],float); d=pd.DataFrame({'muni':mu,'pop':w,**{f'n{t}':w*(L>=t) for t in (55,60,65)}}).groupby('muni').sum().reset_index(); d['variant']=v; d['city']=c; unit_rows.append(d)
    tot[c]=B['pop'].sum(); info.append({'city':c,'pop_buildings':tot[c],'buildings':len(B),'apt_pop_share':B['pop'][B.apt].sum()/tot[c],'receivers':len(R),'median_receivers_per_building':float(n.groupby(R.gid).first().median())})
    print(c,'buildings',len(B),'receivers',len(R),flush=True)
pd.concat(unit_rows).to_csv(f'{OUT}/unit_alloc.csv',index=False)
I=pd.DataFrame(info); I.to_csv(f'{OUT}/cities.csv',index=False); print(I.round(3).to_string())
ti=lambda t:int(np.argmin(np.abs(ED-t)))
def summarize(cs,name):
    P=sum(tot[c] for c in cs); cur={v:sum(acc[c][v] for c in cs)/P for v in V}
    m=np.isin(ucity,cs); cur['A']=Z['acc'][m,iv['A']].sum(0)/Z['tot'][m,iv['A']].sum(); cur['Dpub']=Z['acc'][m,iv['D']].sum(0)/Z['tot'][m,iv['D']].sum()
    r={'set':name,'pop_M':P/1e6}
    for t in (55,60,65):
        for v in ['A','Dpub']+V: r[f'{v}_p{t}']=cur[v][ti(t)]*100
    for v in ['Dpub']+V: r[f'cross_A_{v}']=cross(cur['A'],cur[v]); r[f'cross_A_{v}_nofloor']=cross(cur['A'],cur[v],45,75,0)
    return r
rows=[summarize([c],c) for c in CITIES] if len(CITIES)<=12 else []
U=pd.read_csv(os.path.expanduser('~/results/plateauX/unit_values.csv'),dtype={'city':str,'muni':str})
ward=set(U[U.cls=='ward'].city); cl=U.groupby('city').cls.first()
groups={'All computed cities':CITIES,'Tokyo 23 wards and Osaka':['tokyo23','osaka'],'Without Tokyo 23 wards and Osaka':[c for c in CITIES if c not in ('tokyo23','osaka')],
        'Wards (designated cities and Tokyo)':[c for c in CITIES if c in ward],'Cities of 200,000 or more':[c for c in CITIES if cl.get(c)=='city200k'],
        '50,000-200,000':[c for c in CITIES if cl.get(c)=='city50k'],'Fewer than 50,000':[c for c in CITIES if cl.get(c)=='small']}
for k,cs in groups.items():
    cs=[c for c in cs if c in CITIES]
    if cs: rows.append(summarize(cs,k))
S=pd.DataFrame(rows); S.to_csv(f'{OUT}/allocation_summary.csv',index=False); pd.set_option('display.width',300)
print(S[['set','pop_M']+[f'{v}_p{t}' for t in (55,60,65) for v in ['A','Dpub','D','D1','D2','D1_apt']]].round(2).to_string())
print(S[['set']+[c for c in S.columns if c.startswith('cross')]].round(1).to_string())
