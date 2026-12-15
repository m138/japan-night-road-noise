"""Compare the national estimate (nat_main, uniform receptors) with the PLATEAU facade estimate in the other PLATEAU cities
(compareA.py covers the original 7 cities).
Facade indicators per resident: most exposed facade at 4 m with building screening (main), without screening, screened without
underground expressway sections, and at the height of each residential floor (population split evenly over residential floors).
usage: compareA.py <out dir> [cities]"""
import pandas as pd, numpy as np, geopandas as gpd, shapely, sys, glob, os, pyproj
from scipy.stats import spearmanr
OUT=sys.argv[1]; os.makedirs(OUT,exist_ok=True); H=os.path.expanduser('~/plateau')
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import cityinfo
CL=sys.argv[2] if len(sys.argv)>2 else ','.join(cityinfo.LEG)
CL=open(CL).read().split() if os.path.exists(CL) else CL.split(',')
CITIES={}
for c in CL:
    pc,mu,ep,nm=cityinfo.info(c)
    if os.path.exists(f'{H}/alloc/{c}_bldgA.parquet') and glob.glob(f'{H}/work/{c}/tiles/*_fac.parquet'): CITIES[c]=(pc,ep,nm)
CITIES=dict(sorted(CITIES.items(),key=lambda kv:(kv[1][0],kv[0]))); print('cities',len(CITIES),flush=True)
_REC={}
def rec(pc):
    if pc not in _REC:
        _REC.clear(); _REC[pc]=pd.read_parquet(os.path.expanduser(f'~/out/nat_main/rec_{pc}.parquet'),columns=['KEY_CODE','w','E','dn'])
    return _REC[pc]
HS=np.array([1.5,4.0,7.5,10.5,13.5,18.0,25.5,36.0,50.0]); TH=(55,60,65); BANDS=[0,10,20,50,100,200,1e9]; BL=['0-10','10-20','20-50','50-100','100-200','200+']
def shares(L,w):
    L=np.clip(np.nan_to_num(L,nan=40.0),40,None); s={f'p{t}':w[L>=t].sum()/w.sum() for t in TH}; s['Lmean']=np.average(L,weights=w); s['pop']=w.sum(); return s
rows_sa=[]; rows_b=[]; rows_city=[]; rows_dist=[]
for city,(pc,epsg,jname) in CITIES.items():
    B=pd.read_parquet(f'{H}/alloc/{city}_bldgA.parquet'); B=B[B.rec==1].reset_index(drop=True)
    F=pd.concat([pd.read_parquet(f) for f in glob.glob(f'{H}/work/{city}/tiles/*_fac.parquet')],ignore_index=True).drop_duplicates('gid')
    B=B.merge(F,on='gid',how='left'); miss=B.max1_h1.isna(); print(city,'receptor buildings',len(B),'without facade value',int(miss.sum()),'pop',round(B.loc[miss,'pop'].sum()),flush=True)
    for c in [c for c in F.columns if c.startswith(('max','min'))]: B[c]=B[c].fillna(40.0)
    # distance from the footprint to the nearest census section centre line
    K=gpd.read_parquet(f'{H}/src/{city}_sections.parquet'); tr=pyproj.Transformer.from_crs(6668,epsg,always_xy=True)
    gp=shapely.transform(shapely.from_wkb(B.wkb.values),lambda c: np.c_[tr.transform(c[:,0],c[:,1])])
    ii,kk=shapely.STRtree(K.geometry.values).query_nearest(gp,all_matches=False); B['dn']=np.nan; B.loc[ii,'dn']=shapely.distance(gp[ii],K.geometry.values[kk])
    # per-floor level: residential floors f0..f0+nf-1 at 1.5 + 3(k-1) m, linear in dB between the 9 computed heights
    M1=B[[f'max1_h{j}' for j in range(len(HS))]].to_numpy(); nf=B.nf.clip(lower=1).astype(int).values; f0=B.f0.astype(int).values
    nfc=np.minimum(nf,60); idx=np.repeat(np.arange(len(B)),nfc); k=np.concatenate([np.arange(a,a+n) for a,n in zip(f0,nfc)]); z=np.clip(1.5+3*(k-1),HS[0],HS[-1])
    jj=np.clip(np.searchsorted(HS,z)-1,0,len(HS)-2); t=(z-HS[jj])/(HS[jj+1]-HS[jj]); Lf=M1[idx,jj]*(1-t)+M1[idx,jj+1]*t
    FL=pd.DataFrame({'i':idx,'L':Lf,'w':B['pop'].values[idx]/nfc[idx]})
    B['muni']=B.KEY_CODE.str[:5]
    # national receptors in the same small areas
    A=pd.read_csv(f'{H}/alloc/{city}_smallareas.csv',dtype={'KEY_CODE':str,'PREF':str,'CITY':str}); A['muni']=A.PREF+A.CITY
    R=rec(pc); R=R[R.KEY_CODE.isin(A.KEY_CODE)].copy()
    R['Ln']=np.where(R.E>0,10*np.log10(np.maximum(R.E,1e-30)),np.nan); R['muni']=R.KEY_CODE.str[:5]
    none_keys=set(A.KEY_CODE[A.kind=='none']); Rn=R[R.KEY_CODE.isin(none_keys)]   # areas without any building: national receptors stand in
    def fac_frame(col):
        x=pd.DataFrame({'KEY_CODE':B.KEY_CODE,'muni':B.muni,'L':B[col],'w':B['pop'],'dn':B.dn})
        return pd.concat([x,pd.DataFrame({'KEY_CODE':Rn.KEY_CODE,'muni':Rn.muni,'L':Rn.Ln,'w':Rn.w,'dn':Rn.dn})],ignore_index=True)
    variants={'national':pd.DataFrame({'KEY_CODE':R.KEY_CODE,'muni':R.muni,'L':R.Ln,'w':R.w.astype(float),'dn':R.dn}),
              'facade_open':fac_frame('max0_h1'),'facade':fac_frame('max1_h1'),'facade_notunnel':fac_frame('max1nt_h1'),'facade_quiet':fac_frame('min1_h1')}
    fl=pd.DataFrame({'KEY_CODE':B.KEY_CODE.values[FL.i],'muni':B.muni.values[FL.i],'L':FL.L,'w':FL.w,'dn':B.dn.values[FL.i]})
    variants['facade_floor']=pd.concat([fl,variants['facade'].iloc[len(B):]],ignore_index=True)
    for v,X in variants.items():
        rows_city.append({'city':city,'name':jname,'variant':v,**shares(X.L.values,X.w.values)})
        for (m),g in X.groupby('muni'): rows_b.append({'city':city,'muni':m,'variant':v,**shares(g.L.values,g.w.values)})
        for (kc),g in X.groupby('KEY_CODE'): rows_sa.append({'city':city,'KEY_CODE':kc,'variant':v,**shares(g.L.values,g.w.values)})
        X['band']=pd.cut(X.dn.fillna(1e8),BANDS,labels=BL,right=False)
        for b,g in X.groupby('band',observed=False):
            rows_dist.append({'city':city,'variant':v,'band':b,'pop':g.w.sum(),'pop60':g.w[g.L>=60].sum(),'pop55':g.w[g.L>=55].sum(),'pop65':g.w[g.L>=65].sum()})
    # quiet side: residents >= 60 dB at the most exposed facade whose quietest facade is below 45 / 50 dB
    hi=B.max1_h1>=60
    if B['pop'][hi].sum()>0: rows_city.append({'city':city,'name':jname,'variant':'quiet_side','pop':B['pop'][hi].sum(),'p55':B['pop'][hi&(B.min1_h1<45)].sum()/B['pop'][hi].sum(),
                                        'p60':B['pop'][hi&(B.min1_h1<50)].sum()/B['pop'][hi].sum(),'p65':np.nan,'Lmean':np.average(B.max1_h1[hi]-B.min1_h1[hi],weights=B['pop'][hi])})
    kp=A.groupby('kind').JINKO.sum(); rows_city.append({'city':city,'name':jname,'variant':'alloc_kind','pop':A.JINKO.sum(),**{f'k_{k}':v/A.JINKO.sum() for k,v in kp.items()}})
    B[['gid','KEY_CODE','muni','pop','nf','f0','dn','max0_h1','max1_h1','max1nt_h1','min1_h1']].to_parquet(f'{OUT}/{city}_residents_facade.parquet')
    print('done',city,len(B),flush=True)
C=pd.DataFrame(rows_city); C.to_csv(f'{OUT}/city_summary.csv',index=False)
W=pd.DataFrame(rows_b); W.to_csv(f'{OUT}/ward_values.csv',index=False); SA=pd.DataFrame(rows_sa); SA.to_csv(f'{OUT}/smallarea_values.csv',index=False)
Dd=pd.DataFrame(rows_dist); Dd.to_csv(f'{OUT}/distance_bands.csv',index=False)
# agreement between the national estimate and each facade variant
ag=[]
for lev,T in (('ward',W),('smallarea',SA)):
    P=T.pivot_table(index=[T.columns[0],T.columns[1]],columns='variant',values=['p55','p60','p65','Lmean','pop'])
    for v in ['facade','facade_open','facade_floor','facade_notunnel']:
        for ind in ['p55','p60','p65','Lmean']:
            x=P[(ind,'national')]; y=P[(ind,v)]; w=P[('pop','national')]; m=x.notna()&y.notna()&(w>0)
            if lev=='smallarea': m&=(w>=50)
            r=spearmanr(x[m],y[m]).correlation; d=y[m]-x[m]
            ag.append({'level':lev,'variant':v,'ind':ind,'n':int(m.sum()),'rho':r,'mean_diff':np.average(d,weights=w[m]),'pearson':np.corrcoef(x[m],y[m])[0,1]})
            if lev=='ward':
                for c,g in P[m].groupby(level=0):
                    if len(g)>=5: ag.append({'level':'ward_within_'+c,'variant':v,'ind':ind,'n':len(g),'rho':spearmanr(g[(ind,'national')],g[(ind,v)]).correlation,'mean_diff':np.nan,'pearson':np.nan})
pd.DataFrame(ag).to_csv(f'{OUT}/agreement.csv',index=False)
print(C[C.variant.isin(['national','facade_open','facade','facade_floor','facade_notunnel'])].pivot_table(index='city',columns='variant',values='p60').round(4))
print(pd.DataFrame(ag).query("level in ['ward','smallarea']").round(3).to_string())
