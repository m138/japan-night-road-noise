"""Why the near-road exceedance in Osaka (21.1% of buildings, detailed model with local roads) differs from the official
area-wide assessment (9.4% of dwellings). Same comparison with census roads only (the roads the official assessment covers are main roads),
with population weights (a proxy for dwellings) and with the official zone width (15 m for roads with up to 2 lanes, 20 m otherwise)."""
import os
import pandas as pd, numpy as np, geopandas as gpd, shapely, glob, sys
sys.path.insert(0,os.path.expanduser('~/noise_lib')); import noise_lib as nl
S=os.path.expanduser('~/data'); R=pd.read_parquet(os.path.expanduser('~/out/detailed/receptors_27.parquet')); R=R[R.kind=='bldg'].reset_index(drop=True)
G=gpd.read_parquet(f'{S}/geo/traffic_census_2021_converted.parquet')
K=nl.load_sections_rev(f'{S}/geo/traffic_census_2021_converted.parquet'); K['lanes']=pd.to_numeric(G['車線数'],errors='coerce').values
K=K.drop_duplicates('id'); st=(K.motorway=='1')|K.rt.isin(['1','2']); K=K[~st&K.carw.notna()]
K=gpd.GeoDataFrame(K,geometry='geometry',crs=G.crs)
z=nl.utm_epsg(135.5); Kz=K.to_crs(z); Kz=Kz[Kz.intersects(shapely.box(R.x.min()-500,R.y.min()-500,R.x.max()+500,R.y.max()+500))]
pts=shapely.points(R.x.values,R.y.values); tr=shapely.STRtree(Kz.geometry.values)
ri,gi=tr.query_nearest(pts,max_distance=80,return_distance=False,all_matches=False)
edge=np.full(len(R),np.nan); edge[ri]=shapely.distance(pts[ri],Kz.geometry.values[gi])-Kz.carw.values[gi]/2
lan=np.full(len(R),np.nan); lan[ri]=Kz.lanes.values[gi]
R['edge']=edge; R['zw']=np.where(lan>2,20,15)
def rate(x,std,col='Ln_A10'): return (x[col]>std).mean(), (x['pop']*(x[col]>std)).sum()/x['pop'].sum(), len(x)
out=[]
for lab,mk in (('edge<=20m (as in v4 text)',R.edge<=20),('edge<=official width (15/20 m by lanes)',R.edge<=R.zw)):
    for a in ('Ln_A5','Ln_A10','Ln_A15'):
        b,p,n=rate(R[mk],65,a); out.append({'zone':lab,'screening':a,'n_buildings':n,'share_buildings_gt65':round(b,3),'share_pop_gt65':round(p,3)})
mk=(R.edge>R.zw)&(R.edge<=50)
for a in ('Ln_A5','Ln_A10','Ln_A15'):
    b,p,n=rate(R[mk],60,a); out.append({'zone':'beyond near-road zone to 50 m (std 60 dB)','screening':a,'n_buildings':n,'share_buildings_gt65':round(b,3),'share_pop_gt65':round(p,3)})
O=pd.DataFrame(out); print(O.to_string()); O.to_csv(os.path.expanduser('~/out/rev2/osaka_official_cmp_census_only.csv'),index=False)
print('official: near-road 9.4% of 697,659 dwellings; non-near-road 3.8% of 839,856 dwellings (latest of FY2019-2023)')
