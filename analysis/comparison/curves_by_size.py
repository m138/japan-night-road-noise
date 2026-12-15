"""Threshold curves (share of residents at or above each Lnight, 0.1 dB steps) of the national model (A) and the facade model
(C no screening, D with screening) by size class of unit, and the threshold where A and D cross.
Units: the 320 municipalities and wards (population >= 1000) of the 194 main cities, size classes as in the paper.
Crossing: the lowest threshold (45-70 dB) where A - D changes sign from positive to non-positive, only where max(A, D) >= 0.5%.
usage: curves_by_size.py <decomp dir> <out dir>"""
import pandas as pd, numpy as np, sys, os, glob
DD,OUT=sys.argv[1:3]
RS=pd.read_csv(os.path.expanduser('~/results/plateauX/city_res_share.csv'),dtype={'city':str}); main=set(RS.city[RS.main])
U=pd.read_csv(os.path.expanduser('~/results/plateauX/unit_values.csv'),dtype={'city':str,'muni':str}); U=U[U.main&(U.upop>=1000)][['muni','cls']]
cls=dict(zip(U.muni,U.cls))
L=lambda x: np.clip(np.nan_to_num(np.asarray(x,dtype=float),nan=40.0),40,None)
ED=np.round(np.arange(40,80.01,0.1),1)   # thresholds
def curve(Lv,w):
    h,_=np.histogram(Lv,bins=np.r_[ED,1e9],weights=w); return np.cumsum(h[::-1])[::-1]   # weight at or above each threshold
acc={}; tot={}
for f in sorted(glob.glob(f'{DD}/*_bld.parquet')):
    city=os.path.basename(f)[:-len('_bld.parquet')]
    if city not in main: continue
    R=pd.read_parquet(f'{DD}/{city}_rec.parquet'); B=pd.read_parquet(f); Rn=R[R.kind=='none']
    V={'A':(L(R.LA),R.w.values,R.KEY_CODE.str[:5].values)}
    for v,col in (('C','max0_h1'),('D','max1_h1')):
        V[v]=(np.r_[L(B[col]),L(Rn.LA)],np.r_[B['pop'].values,Rn.w.values],np.r_[B.KEY_CODE.str[:5].values,Rn.KEY_CODE.str[:5].values])
    for v,(Lv,w,mu) in V.items():
        for m in np.unique(mu):
            if m not in cls: continue
            k=mu==m; acc[(m,v)]=acc.get((m,v),0)+curve(Lv[k],w[k]); tot[(m,v)]=tot.get((m,v),0)+w[k].sum()
units=sorted({m for m,_ in acc})
def cross(a,d):
    s=a-d; ok=(np.maximum(a,d)>=0.005)&(ED>=45)&(ED<=70)
    for i in range(1,len(ED)):
        if ok[i] and ok[i-1] and s[i-1]>0 and s[i]<=0:
            return ED[i-1]+0.1*s[i-1]/(s[i-1]-s[i])
    return np.nan
rows=[]; crows=[]
groups={'all':units,**{c:[m for m in units if cls[m]==c] for c in ['ward','city200k','city50k','small']}}
for g,ms in groups.items():
    cur={v:sum(acc[(m,v)] for m in ms)/sum(tot[(m,v)] for m in ms) for v in 'ACD'}
    x=cross(cur['A'],cur['D']); i60=int(np.where(ED==60)[0][0])
    rows.append({'group':g,'units':len(ms),'cross_AD':x,'A_p60':cur['A'][i60]*100,'D_p60':cur['D'][i60]*100,'diff_p60':(cur['D'][i60]-cur['A'][i60])*100,
                 'A_p55':cur['A'][i60-50]*100,'D_p55':cur['D'][i60-50]*100,'A_p65':cur['A'][i60+50]*100,'D_p65':cur['D'][i60+50]*100})
    for t in range(45,71): crows.append({'group':g,'threshold':t,**{v:cur[v][np.where(ED==t)[0][0]] for v in 'ACD'}})
O=pd.DataFrame(rows)
# unit-level crossings
ux=[]
for m in units:
    a=acc[(m,'A')]/tot[(m,'A')]; d=acc[(m,'D')]/tot[(m,'D')]; ux.append({'muni':m,'cls':cls[m],'cross_AD':cross(a,d)})
UX=pd.DataFrame(ux)
S=UX.groupby('cls').cross_AD.agg(n='size',crossed=lambda s: s.notna().sum(),median='median',q25=lambda s: s.quantile(.25),q75=lambda s: s.quantile(.75))
S.loc['all']=[len(UX),UX.cross_AD.notna().sum(),UX.cross_AD.median(),UX.cross_AD.quantile(.25),UX.cross_AD.quantile(.75)]
O=O.merge(S.reset_index().rename(columns={'cls':'group','n':'n_units','crossed':'units_crossing','median':'unit_cross_median','q25':'unit_cross_q25','q75':'unit_cross_q75'}),on='group')
pd.set_option('display.width',250); print(O.round(2).to_string())
O.to_csv(f'{OUT}/crossing_by_size.csv',index=False); UX.to_csv(f'{OUT}/crossing_units.csv',index=False); pd.DataFrame(crows).to_csv(f'{OUT}/threshold_curves_by_size.csv',index=False)
