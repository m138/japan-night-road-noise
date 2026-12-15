"""Aggregate the decomposition runs (decomp.py) over the 194 main cities: threshold curves, distance definitions, unit agreement.
Variants: A national (uniform receptors, line sources), B same receptors with the facade source set (point sources, motorways 10 m),
B2 building centroids with building population (no screening), C most exposed facade without screening, D with screening.
Small areas without any building keep the national receptors (value A) in B2, C and D, as in compareX.py.
usage: agg_decomp.py <decomp dir> <out dir>"""
import pandas as pd, numpy as np, sys, os, glob
from scipy.stats import spearmanr
DD,OUT=sys.argv[1:3]; os.makedirs(OUT,exist_ok=True)
RS=pd.read_csv(os.path.expanduser('~/results/plateauX/city_res_share.csv'),dtype={'city':str})
main=set(RS.city[RS.main])
L=lambda x: np.clip(np.nan_to_num(np.asarray(x,dtype=float),nan=40.0),40,None)
TH=np.arange(40,76); BANDS=[0,10,20,50,100,200,1e9]; BL=['0-10','10-20','20-50','50-100','100-200','200+']
curves={v:np.zeros(len(TH)) for v in 'A B B2 C D'.split()}; tot={v:0.0 for v in curves}
dist=[]; units=[]; ctab=[]
for f in sorted(glob.glob(f'{DD}/*_bld.parquet')):
    city=os.path.basename(f)[:-len('_bld.parquet')]
    if city not in main: continue
    R=pd.read_parquet(f'{DD}/{city}_rec.parquet'); B=pd.read_parquet(f)
    Rn=R[R.kind=='none']
    V={'A':(L(R.LA),R.w.values,R.dn.values,R.dn.values,R.KEY_CODE.str[:5].values),
       'B':(L(R.LB),R.w.values,R.dn.values,R.dn.values,R.KEY_CODE.str[:5].values)}
    for v,col in (('B2','LB2'),('C','max0_h1'),('D','max1_h1')):
        V[v]=(np.r_[L(B[col]),L(Rn.LA)],np.r_[B['pop'].values,Rn.w.values],np.r_[B.dn.values,Rn.dn.values],np.r_[B.dc.values,Rn.dn.values],
              np.r_[B.KEY_CODE.str[:5].values,Rn.KEY_CODE.str[:5].values])
    row={'city':city}
    for v,(Lv,w,dfoot,dcen,mu) in V.items():
        curves[v]+=np.array([w[Lv>=t].sum() for t in TH]); tot[v]+=w.sum()
        for t in (55,60,65): row[f'{v}_p{t}']=w[Lv>=t].sum()/w.sum()
        row[f'{v}_pop']=w.sum()
        for dname,dv in (('foot',dfoot),('cent',dcen)):
            b=pd.cut(np.nan_to_num(dv,nan=1e8),BANDS,labels=BL,right=False)
            g=pd.DataFrame({'b':b,'w':w,'w60':w*(Lv>=60),'w55':w*(Lv>=55),'w65':w*(Lv>=65)}).groupby('b',observed=False).sum()
            for bl,r in g.iterrows(): dist.append({'city':city,'variant':v,'def':dname,'band':bl,**r.to_dict()})
        U=pd.DataFrame({'muni':mu,'w':w,'w55':w*(Lv>=55),'w60':w*(Lv>=60),'w65':w*(Lv>=65)}).groupby('muni').sum().reset_index(); U['variant']=v; U['city']=city; units.append(U)
    ctab.append(row)
C=pd.DataFrame(ctab); C.to_csv(f'{OUT}/decomp_city.csv',index=False)
CV=pd.DataFrame({'threshold':TH,**{v:curves[v]/tot[v] for v in curves}}); CV.to_csv(f'{OUT}/threshold_curves.csv',index=False)
D=pd.DataFrame(dist); D.to_csv(f'{OUT}/distance_definitions_city.csv',index=False)
U=pd.concat(units,ignore_index=True); U.to_csv(f'{OUT}/decomp_units_raw.csv',index=False)
# pooled
pd.set_option('display.width',220)
print('pooled shares (main, %d cities, pop %.0f)'%(len(C),tot['A']))
print((CV.set_index('threshold').loc[[45,50,55,60,65,70]]*100).round(2))
Dp=D.groupby(['variant','def','band'],observed=False)[['w','w60','w55','w65']].sum().reset_index()
for v in 'A B B2 C D'.split():
    for dn in ('foot','cent'):
        x=Dp[(Dp.variant==v)&(Dp['def']==dn)].set_index('band')
        if v in ('A','B') and dn=='cent': continue
        print(v,dn,'pop share by band',(x.w/x.w.sum()*100).round(1).to_dict(),' >=60 by band',(x.w60/x.w60.sum()*100).round(1).to_dict())
Dp.to_csv(f'{OUT}/distance_definitions_pooled.csv',index=False)
# unit agreement with A (units: municipality or ward, national population >= 1000)
P=U.pivot_table(index=['city','muni'],columns='variant',values=['w','w55','w60','w65'],aggfunc='sum')
pop=P[('w','A')]; m=pop>=1000
rows=[]
for v in ['B','B2','C','D']:
    for t in (55,60,65):
        x=(P[(f'w{t}','A')]/P[('w','A')])[m]; y=(P[(f'w{t}',v)]/P[('w',v)])[m]
        rows.append({'variant':v,'ind':f'p{t}','n':int(m.sum()),'rho':spearmanr(x,y).correlation})
A=pd.DataFrame(rows); A.to_csv(f'{OUT}/decomp_unit_rho.csv',index=False); print(A.round(3).to_string())
