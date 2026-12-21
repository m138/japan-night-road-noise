"""Does it matter that the national model (A) in the allocation tables refers to all residents of the cities?
Compares, for the sets of cities of allocation.py, the national model for all residents (A_all, 50.9 million in the 194 cities) with the
national model restricted to the residents of the allocation analysis (A_bld, 50.7 million): shares at 55/60/65 dB, crossovers with
D, D1 and D2, and the ranking metrics of allocation_rank.py (320 municipalities).
Input: <dir>/unit_curves_A_bld.npz (same_residents_A.py), <dir>/alloc_curves.npz (alloc_curves.py),
       <alloc dir>/unit_alloc.csv and allocation_summary.csv (allocation.py).
Output: <dir>/same_residents_summary.csv, <dir>/same_residents_ranking.csv.
usage: same_residents_check.py <dir> <alloc dir>"""
import pandas as pd, numpy as np, sys, os
from scipy.stats import spearmanr
D5,D2=sys.argv[1:3]
ZA=np.load(f'{D5}/unit_curves_A_bld.npz'); units=ZA['units']; ucity=ZA['city']; ED=ZA['ED']; ACC=ZA['acc']; TOT=ZA['tot']
ZC=np.load(f'{D5}/alloc_curves.npz'); ccity=list(ZC['city']); V=list(ZC['variants']); EDc=ZC['ED']; CA=ZC['acc']; CT=ZC['tot']
n=min(len(ED),len(EDc)); assert np.allclose(ED[:n],EDc[:n]); ED=ED[:n]
ti=lambda t:int(np.argmin(np.abs(ED-t)))
def cross(a,d,lo=45,hi=70,floor=0.005):
    s=a-d; ok=(np.maximum(a,d)>=floor)&(ED>=lo)&(ED<=hi)
    for i in range(1,len(ED)):
        if ok[i] and ok[i-1] and s[i-1]>0 and s[i]<=0: return ED[i-1]+0.1*s[i-1]/(s[i-1]-s[i])
    return np.nan
U=pd.read_csv(os.path.expanduser('~/results/plateauX/unit_values.csv'),dtype={'city':str,'muni':str})
ward=set(U[U.cls=='ward'].city); cl=U.groupby('city').cls.first()
groups={'All computed cities':ccity,'Tokyo 23 wards and Osaka':['tokyo23','osaka'],'Without Tokyo 23 wards and Osaka':[c for c in ccity if c not in ('tokyo23','osaka')],
        'Wards (designated cities and Tokyo)':[c for c in ccity if c in ward],'Cities of 200,000 or more':[c for c in ccity if cl.get(c)=='city200k'],
        '50,000-200,000':[c for c in ccity if cl.get(c)=='city50k'],'Fewer than 50,000':[c for c in ccity if cl.get(c)=='small']}
ci={c:i for i,c in enumerate(ccity)}; rows=[]
for name,cs in groups.items():
    ix=[ci[c] for c in cs]; P=CT[ix].sum(); cur={v:CA[ix,j,:n].sum(0)/P for j,v in enumerate(V)}
    m=np.isin(ucity,cs)
    for j,a in enumerate(('A_all','A_bld')): cur[a]=ACC[m,j,:n].sum(0)/TOT[m,j].sum()
    r={'set':name,'pop_alloc_M':P/1e6,'pop_A_all_M':TOT[m,0].sum()/1e6,'pop_A_bld_M':TOT[m,1].sum()/1e6}
    for t in (55,60,65):
        for v in ['A_all','A_bld']+V: r[f'{v}_p{t}']=cur[v][ti(t)]*100
    for a in ('A_all','A_bld'):
        for v in V: r[f'cross_{a}_{v}']=cross(cur[a],cur[v]); r[f'cross_{a}_{v}_nofloor']=cross(cur[a],cur[v],45,75,0)
    rows.append(r)
S=pd.DataFrame(rows); S.to_csv(f'{D5}/same_residents_summary.csv',index=False); pd.set_option('display.width',320); pd.set_option('display.max_columns',60)
print(S[['set','pop_alloc_M','pop_A_all_M','pop_A_bld_M']+[f'{a}_p{t}' for t in (55,60,65) for a in ('A_all','A_bld')]].round(3).to_string())
print(S[['set']+[f'cross_{a}_{v}{s}' for v in ('D','D1_apt','D2_apt') for a in ('A_all','A_bld') for s in ('','_nofloor')]].round(2).to_string())
print(S[['set']+[f'cross_{a}_{v}{s}' for v in ('D1','D2') for a in ('A_all','A_bld') for s in ('','_nofloor')]].round(2).to_string())
# consistency with the earlier summary (A for all residents)
O=pd.read_csv(f'{D2}/allocation_summary.csv')
for c in O.columns:
    if c.startswith(('D_p','D1_p','D2_p','D1_apt_p','D2_apt_p','A_p')):
        new=S[c.replace('A_p','A_all_p')] if c.startswith('A_p') else S[c]
        assert np.allclose(O[c],new,atol=2e-4), (c,O[c].values,new.values)
for v in V:
    a=O[f'cross_A_{v}'].values; b=S[f'cross_A_all_{v}'].values; assert np.allclose(a,b,atol=1e-6,equal_nan=True), (v,a,b)
print('matches allocation_summary.csv (shares and crossovers with A for all residents)')
# ranking metrics with either version of A
Us=U[U.main&(U.upop>=1000)].set_index('muni'); ui={m:i for i,m in enumerate(units)}; sel=np.array([ui[m] for m in Us.index]); upop=Us.upop.values; nn=len(sel); k=int(round(0.2*nn)); order=lambda x: np.lexsort((-upop,-x))
X=pd.read_csv(f'{D2}/unit_alloc.csv',dtype={'muni':str,'city':str}); rk=[]
for t in (55,60,65):
    for j,a in enumerate(('A_all','A_bld')):
        av=ACC[sel,j,ti(t)]/TOT[sel,j]; oa=order(av)
        for v in V:
            x=X[X.variant==v].set_index('muni'); p=np.nan_to_num((x[f'n{t}']/x['pop']).reindex(Us.index).values); T=set(order(p)[:k]); r={'threshold':t,'A':a,'variant':v,'rho_A':spearmanr(av,p)[0]}
            for q in (20,30,40): r[f'cap{q}']=len(T&set(oa[:int(round(q/100*nn))]))
            rk.append(r)
R=pd.DataFrame(rk); R.to_csv(f'{D5}/same_residents_ranking.csv',index=False)
W=R.pivot_table(index=['threshold','variant'],columns='A',values=['rho_A','cap20','cap30','cap40']); print(W.round(4).to_string())
print('municipal shares of A at 60 dB: max abs difference (points)',np.abs(ACC[sel,0,ti(60)]/TOT[sel,0]-ACC[sel,1,ti(60)]/TOT[sel,1]).max()*100, 'rho between the two',spearmanr(ACC[sel,0,ti(60)]/TOT[sel,0],ACC[sel,1,ti(60)]/TOT[sel,1])[0])
