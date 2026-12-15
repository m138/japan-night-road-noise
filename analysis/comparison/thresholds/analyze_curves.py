"""threshold curves by size class and weighting, crossing thresholds, per-floor values, and ranking metrics by threshold.
Input: unit_curves.npz (unit_curves.py). Units for ranking: the 320 units (main cities, national population >= 1000).
Crossing: the threshold where P_A - P_X changes sign from > 0 to <= 0 (P_X = facade model), linear interpolation on 0.1 dB steps,
searched in 45-70 dB and only where max(P_A, P_X) >= 0.5% at both neighbouring steps; the number of sign changes is also counted.
Ranking: Spearman rho (average ranks for ties), partial rho given population density (ranks, linear residuals),
top-20% overlap (64 of 320; ties ordered by population, larger first).
usage: analyze_curves.py <npz> <out dir>"""
import pandas as pd, numpy as np, sys, os
from scipy.stats import spearmanr, rankdata
NZ,OUT=sys.argv[1:3]; os.makedirs(OUT,exist_ok=True)
Z=np.load(NZ); units=Z['units']; ucity=Z['city']; VV=list(Z['variants']); ED=Z['ED']; ACC=Z['acc']; TOT=Z['tot']
iv={v:i for i,v in enumerate(VV)}
U=pd.read_csv(os.path.expanduser('~/results/plateauX/unit_values.csv'),dtype={'city':str,'muni':str})
U=U[U.main&(U.upop>=1000)].set_index('muni')
ui={m:i for i,m in enumerate(units)}; sel=np.array([ui[m] for m in U.index]); cls=U.cls.values; dens=U.dens.values; upop=U.upop.values
ti=lambda t: int(np.argmin(np.abs(ED-t)))
def share(ix,v): return ACC[ix,iv[v]].sum(0)/TOT[ix,iv[v]].sum()
def cross(a,d,lo=45,hi=70,floor=0.005):
    s=a-d; ok=(np.maximum(a,d)>=floor)&(ED>=lo)&(ED<=hi)
    for i in range(1,len(ED)):
        if ok[i] and ok[i-1] and s[i-1]>0 and s[i]<=0: return ED[i-1]+0.1*s[i-1]/(s[i-1]-s[i])
    return np.nan
def nchange(a,d,lo=45,hi=70,floor=0.005):
    s=np.sign(a-d); ok=(np.maximum(a,d)>=floor)&(ED>=lo)&(ED<=hi); s=s[ok&(s!=0)]; return int((np.diff(s)!=0).sum())
allix=np.arange(len(units))
# 1. pooled curves (all 194 cities, every unit) -- check against the earlier aggregation
P=pd.DataFrame({'threshold':np.arange(40,76),**{v:[share(allix,v)[ti(t)]*100 for t in range(40,76)] for v in VV}})
P.to_csv(f'{OUT}/pooled_curves.csv',index=False); print(P.set_index('threshold').loc[[45,50,55,60,65,70]].round(2))
# 2. groups x weighting
groups={'all':np.arange(len(sel)),**{c:np.where(cls==c)[0] for c in ['ward','city200k','city50k','small']}}
def unit_share(j,v): return ACC[sel[j],iv[v]]/max(TOT[sel[j],iv[v]],1e-9)
cities=sorted(set(ucity))
def city_share(c,v):
    ix=np.where(ucity==c)[0]; return ACC[ix,iv[v]].sum(0)/TOT[ix,iv[v]].sum()
rows=[]; crv=[]
for g,js in groups.items():
    for wt in ('pop','unit'):
        if wt=='pop': cur={v:ACC[sel[js],iv[v]].sum(0)/TOT[sel[js],iv[v]].sum() for v in VV}
        else: cur={v:np.mean([unit_share(j,v) for j in js],axis=0) for v in VV}
        r={'group':g,'weight':wt,'n':len(js)}
        for x in ('D','F','C'):
            r[f'cross_A{x}']=cross(cur['A'],cur[x]); r[f'nchange_A{x}']=nchange(cur['A'],cur[x]); r[f'cross_A{x}_nofloor']=cross(cur['A'],cur[x],45,75,0)
        for t in (55,60,65):
            for v in ('A','C','D','F'): r[f'{v}_p{t}']=cur[v][ti(t)]*100
        rows.append(r)
        for t in range(45,71): crv.append({'group':g,'weight':wt,'threshold':t,**{v:cur[v][ti(t)]*100 for v in VV}})
cur={v:np.mean([city_share(c,v) for c in cities],axis=0) for v in VV}
r={'group':'all','weight':'city','n':len(cities)}
for x in ('D','F','C'):
    r[f'cross_A{x}']=cross(cur['A'],cur[x]); r[f'nchange_A{x}']=nchange(cur['A'],cur[x]); r[f'cross_A{x}_nofloor']=cross(cur['A'],cur[x],45,75,0)
for t in (55,60,65):
    for v in ('A','C','D','F'): r[f'{v}_p{t}']=cur[v][ti(t)]*100
rows.append(r)
for t in range(45,71): crv.append({'group':'all','weight':'city','threshold':t,**{v:cur[v][ti(t)]*100 for v in VV}})
G=pd.DataFrame(rows); G.to_csv(f'{OUT}/crossing_by_group_weight.csv',index=False); pd.DataFrame(crv).to_csv(f'{OUT}/curves_by_group_weight.csv',index=False)
pd.set_option('display.width',250); print(G[['group','weight','n','cross_AD','nchange_AD','cross_AD_nofloor','cross_AF','nchange_AF','A_p60','D_p60','F_p60','A_p65','D_p65','F_p65']].round(2).to_string())
# 3. unit-level crossings and the number of sign changes
ux=[]
for j in range(len(sel)):
    a=unit_share(j,'A'); d=unit_share(j,'D'); f=unit_share(j,'F')
    ux.append({'muni':U.index[j],'cls':cls[j],'cross_AD':cross(a,d),'nchange_AD':nchange(a,d),'cross_AF':cross(a,f),'nchange_AF':nchange(a,f),
               'Dmax':ED[np.where(d>0)[0].max()] if (d>0).any() else np.nan})
UX=pd.DataFrame(ux); UX.to_csv(f'{OUT}/crossing_units_v4.csv',index=False)
print('units with >1 sign change (A vs D):',(UX.nchange_AD>1).sum(),' crossing A-D:',UX.cross_AD.notna().sum(),' A-F:',UX.cross_AF.notna().sum(),'median',UX.cross_AF.median().round(1))
# 4. ranking metrics by threshold
def partial(x,y,z):
    rx,ry,rz=rankdata(x),rankdata(y),rankdata(z)
    ex=rx-np.polyval(np.polyfit(rz,rx,1),rz); ey=ry-np.polyval(np.polyfit(rz,ry,1),rz); return np.corrcoef(ex,ey)[0,1]
def top(x,k): return set(np.lexsort((-upop,-x))[:k])
k=int(round(0.2*len(sel))); rk=[]
for t in range(45,71):
    j=ti(t); sh={v:np.array([ACC[s,iv[v],j]/TOT[s,iv[v]] for s in sel]) for v in VV}
    r={'threshold':t,'A_pooled':ACC[sel,iv['A'],j].sum()/TOT[sel,iv['A']].sum()*100,'D_pooled':ACC[sel,iv['D'],j].sum()/TOT[sel,iv['D']].sum()*100,
       'F_pooled':ACC[sel,iv['F'],j].sum()/TOT[sel,iv['F']].sum()*100,'A_zero':int((sh['A']==0).sum()),'D_zero':int((sh['D']==0).sum()),'F_zero':int((sh['F']==0).sum())}
    for x in ('D','F'):
        r[f'rho_A{x}']=spearmanr(sh['A'],sh[x]).correlation; r[f'prho_A{x}']=partial(sh['A'],sh[x],dens); r[f'top20_A{x}']=len(top(sh['A'],k)&top(sh[x],k))/k
    rk.append(r)
RK=pd.DataFrame(rk); RK.to_csv(f'{OUT}/ranking_by_threshold.csv',index=False); print(RK.round(3).to_string())
# 5. 4 m vs per-floor by size class (population-weighted)
sz=[]
for g,js in groups.items():
    for t in (55,60,65):
        a,d,f=[ACC[sel[js],iv[v],ti(t)].sum()/TOT[sel[js],iv[v]].sum()*100 for v in 'ADF']
        sz.append({'group':g,'threshold':t,'A':a,'D_4m':d,'F_floor':f,'F_minus_D':f-d,'F_over_D':f/d if d>0 else np.nan,'D_over_A':d/a if a>0 else np.nan,'F_over_A':f/a if a>0 else np.nan})
SZ=pd.DataFrame(sz); SZ.to_csv(f'{OUT}/floor_vs_4m_by_size.csv',index=False); print(SZ.round(2).to_string())
