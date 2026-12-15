import pandas as pd, numpy as np, geopandas as gpd, sys, pyogrio, glob, os
from scipy.stats import spearmanr, rankdata
U=pd.read_csv(os.path.expanduser('~/results/plateauX/unit_values.csv'),dtype={'city':str,'muni':str})
U=U[U.main&(U.upop>=1000)].copy(); n=len(U); print('units',n)
x=U.p60_national.values; y=U.p60_facade.values
rx=rankdata(-x); ry=rankdata(-y)
out={}
for q in (0.1,0.2):
    k=int(round(q*n)); a=set(np.argsort(-x)[:k]); b=set(np.argsort(-y)[:k]); out[f'top{int(q*100)}_overlap']=len(a&b)/k; out[f'top{int(q*100)}_k']=k
dr=np.abs(rx-ry); out['rankchange_median']=np.median(dr); out['rankchange_p90']=np.percentile(dr,90); out['rankchange_max']=dr.max()
def partial(x,y,z):
    rx,ry,rz=rankdata(x),rankdata(y),rankdata(z)
    ex=rx-np.polyval(np.polyfit(rz,rx,1),rz); ey=ry-np.polyval(np.polyfit(rz,ry,1),rz); return np.corrcoef(ex,ey)[0,1]
out['rho']=spearmanr(x,y).correlation; out['partial_rho_density']=partial(x,y,U.dens.values)
# quintile agreement
qx=pd.qcut(rx,5,labels=False); qy=pd.qcut(ry,5,labels=False); out['same_quintile']=(qx==qy).mean(); out['within1_quintile']=(np.abs(qx-qy)<=1).mean()
for ind in ('p55','p65'):
    out[f'partial_rho_density_{ind}']=partial(U[f'{ind}_national'],U[f'{ind}_facade'],U.dens.values)
print({k:round(v,3) for k,v in out.items()})
pd.Series(out).to_csv('res/unit_ranking_metrics.csv')
# representativeness: units in the 194 cities vs all other units (municipalities; wards of designated cities)
N=pd.read_csv(os.path.expanduser('~/out/nat_main/municipal_main.csv'),dtype={'muni':str})
ar={}
for f in sorted(glob.glob(os.path.expanduser('~/data/estat_all/shp/r2ka*.shp'))):
    d=pyogrio.read_dataframe(f,read_geometry=False,columns=['PREF','CITY','HCODE','AREA']); ar.update((d[d.HCODE==8101].groupby(d.PREF+d.CITY).AREA.sum()/1e6).to_dict())
N['area']=N.muni.map(ar); N['dens']=N.w/N.area
# census road length per unit: sections clipped to unit polygons is heavy; use the section's municipality code
K=gpd.read_parquet(os.path.expanduser('~/data/geo/traffic_census_2021_converted.parquet')); K=K.drop_duplicates('census')
K['muni']=K['市区町村コード'].astype(str).str.zfill(5); K=K.to_crs(6933); K['km']=K.length/1000
rl=K.groupby('muni').km.sum(); print('section muni codes matching units',N.muni.isin(rl.index).mean().round(3))
N['road_km']=N.muni.map(rl).fillna(0); N['road_dens']=N.road_km/N.area
N['in194']=N.muni.isin(U.muni)
def s(g): return pd.Series({'units':len(g),'pop_m':g.w.sum()/1e6,'dens_median':g.dens.median(),'dens_popw':np.average(g.dens,weights=g.w),'road_dens_median':g.road_dens.median(),
                            'road_dens_popw':np.average(g.road_dens,weights=g.w),'p60_popw':np.average(g.p60,weights=g.w),'p60_median':g.p60.median()})
S=N[N.w>=1000].groupby('in194').apply(s); print(S.round(3).T); S.to_csv('res/representativeness.csv')
