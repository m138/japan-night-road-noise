"""Largest cities: pooled shares and crossover thresholds with Tokyo 23 wards / Osaka / all designated-city wards excluded,
leave-one-city-out ranges, and each city's contribution to the net and absolute differences (D - A) at 55/60/65 dB.
Input: ~/thresholds/unit_curves.npz (unit_curves.py), unit_values.csv. usage: exclude_cities.py <out dir>"""
import numpy as np, pandas as pd, sys, os
OUT=sys.argv[1]; os.makedirs(OUT,exist_ok=True)
Z=np.load(os.path.expanduser('~/thresholds/unit_curves.npz')); units=Z['units']; ucity=Z['city']; VV=list(Z['variants']); ED=Z['ED']; ACC=Z['acc']; TOT=Z['tot']
iv={v:i for i,v in enumerate(VV)}; ti=lambda t:int(np.argmin(np.abs(ED-t)))
U=pd.read_csv(os.path.expanduser('~/results/plateauX/unit_values.csv'),dtype={'city':str,'muni':str})
main=set(U[U.main].city); ix_main=np.array([c in main for c in ucity])
cls=pd.Series(U.drop_duplicates('muni').set_index('muni').cls); ucls=np.array([cls.get(m,'') for m in units])
def cross(a,d,lo=45,hi=70,floor=0.005):
    s=a-d; ok=(np.maximum(a,d)>=floor)&(ED>=lo)&(ED<=hi)
    for i in range(1,len(ED)):
        if ok[i] and ok[i-1] and s[i-1]>0 and s[i]<=0: return ED[i-1]+0.1*s[i-1]/(s[i-1]-s[i])
    return np.nan
def summ(mask,name):
    cur={v:ACC[mask,iv[v]].sum(0)/TOT[mask,iv[v]].sum() for v in VV}
    r={'set':name,'n_units':int(mask.sum()),'pop_M':TOT[mask,iv['A']].sum()/1e6,'n_cities':len(set(ucity[mask]))}
    for t in (55,60,65):
        for v in ('A','D','F'): r[f'{v}_p{t}']=cur[v][ti(t)]*100
    r['cross_AD']=cross(cur['A'],cur['D']); r['cross_AF']=cross(cur['A'],cur['F']); r['cross_AD_nofloor']=cross(cur['A'],cur['D'],45,75,0); r['cross_AF_nofloor']=cross(cur['A'],cur['F'],45,75,0)
    return r
rows=[summ(ix_main,'194 cities'),summ(ix_main&(ucity!='tokyo23'),'excl. Tokyo 23 wards'),summ(ix_main&(ucity!='osaka'),'excl. Osaka'),
      summ(ix_main&~np.isin(ucity,['tokyo23','osaka']),'excl. Tokyo 23 wards and Osaka'),summ(ix_main&(ucls!='ward'),'excl. all wards (designated cities, Tokyo)')]
R=pd.DataFrame(rows); R.to_csv(f'{OUT}/exclusion_sets.csv',index=False); pd.set_option('display.width',250); print(R.round(2).to_string())
# leave one city out
lo=[summ(ix_main&(ucity!=c),c) for c in sorted(main)]; L=pd.DataFrame(lo); L.to_csv(f'{OUT}/leave_one_city_out.csv',index=False)
print('LOCO ranges'); print(L[[c for c in L.columns if c.startswith(('A_','D_','F_','cross'))]].agg(['min','max']).round(2).to_string())
print('most influential:',{c:L.loc[(L[c]-R.loc[0,c]).abs().idxmax(),'set'] for c in ['D_p65','A_p65','cross_AD']})
# contributions of each city to D - A (people)
C=[]
for c in sorted(main):
    m=ix_main&(ucity==c); r={'city':c,'pop':TOT[m,iv['A']].sum()}
    for t in (55,60,65):
        for v in ('A','D','F'): r[f'n{v}{t}']=ACC[m,iv[v],ti(t)].sum()
    C.append(r)
C=pd.DataFrame(C)
for t in (55,60,65):
    for v in ('D','F'):
        d=C[f'n{v}{t}']-C[f'nA{t}']; C[f'diff{v}{t}']=d
        tw=C.city.isin(['tokyo23','osaka'])
        print(f'{v}-A at {t} dB: net {d.sum()/1e3:.0f}k, Tokyo+Osaka net {d[tw].sum()/1e3:.0f}k ({d[tw].sum()/d.sum()*100:.0f}% of net); abs sum {d.abs().sum()/1e3:.0f}k, Tokyo+Osaka {d[tw].abs().sum()/d.abs().sum()*100:.0f}% of abs; pop share {C['pop'][tw].sum()/C['pop'].sum()*100:.1f}%')
C.to_csv(f'{OUT}/city_contrib.csv',index=False)
