"""Urban-form indicators of the 320 units, measured inside the populated small areas (census population > 0)
of each unit so that forest and farmland do not dilute them:
  coverage   building footprint area (all PLATEAU buildings >= 10 m2) / populated area
  height     footprint-area-weighted mean building height (height, else storeys x 3 m, else 7 m; at least 2.5 m, as shieldA.py)
  nearroad   share of residents allocated to buildings whose centroid is within 20 m of a census section centre line
  roaddens   census section length inside the populated area (km/km2);  vkt  24-h vehicle-km per km2 of populated area
  dens       population (national model) per km2 of populated area
usage: urban_form.py <decomp dir> <out csv>"""
import pandas as pd, numpy as np, geopandas as gpd, pyogrio, shapely, sys, os, glob
DD,OUT=sys.argv[1:3]; H=os.path.expanduser('~/plateau'); sys.path.insert(0,f'{H}/code'); import cityinfo
RS=pd.read_csv(os.path.expanduser('~/results/plateauX/city_res_share.csv'),dtype={'city':str}); main=sorted(RS.city[RS.main])
VC='２４時間自動車類交通量（上下合計）／合計（台）'
K=gpd.read_parquet(os.path.expanduser('~/data/geo/traffic_census_2021_converted.parquet'),columns=['census',VC,'geometry']); K=K[~K.geometry.to_wkb().duplicated()].reset_index(drop=True)
K['vol']=K[VC].fillna(K[VC].median())
SA={}
def small_areas(pc):
    if pc not in SA:
        SA.clear(); g=pyogrio.read_dataframe(os.path.expanduser(f'~/data/estat_all/shp/r2ka{pc}.shp'),columns=['KEY_CODE','HCODE','AREA','JINKO'])
        SA[pc]=g[(g.HCODE==8101)&(g.JINKO>0)]
    return SA[pc]
rows=[]
for city in sorted(main,key=lambda c: cityinfo.info(c)[0]):
    pc,_,epsg,_=cityinfo.info(city)
    A=pd.read_csv(f'{H}/alloc/{city}_smallareas.csv',dtype={'KEY_CODE':str}); keys=set(A.KEY_CODE.str.zfill(9))
    S=small_areas(pc); S=S[S.KEY_CODE.isin(keys)].to_crs(epsg); S['muni']=S.KEY_CODE.str[:5]
    B=pd.read_parquet(f'{H}/alloc/{city}_bldgA.parquet',columns=['height','storeys','area','KEY_CODE'])
    B['hb']=B.height.where(B.height>0).fillna(B.storeys.where(B.storeys<200)*3.0).fillna(7.0).clip(lower=2.5)
    B=B[(B.area>=10)&B.KEY_CODE.isin(set(S.KEY_CODE))]; B['muni']=B.KEY_CODE.str[:5]
    D=pd.read_parquet(f'{DD}/{city}_bld.parquet',columns=['KEY_CODE','pop','dc']); D['muni']=D.KEY_CODE.str[:5]
    R=pd.read_parquet(f'{DD}/{city}_rec.parquet',columns=['KEY_CODE','w']); R['muni']=R.KEY_CODE.str[:5]
    Kc=K.cx[S.to_crs(K.crs).total_bounds[0]-0.01:S.to_crs(K.crs).total_bounds[2]+0.01,S.to_crs(K.crs).total_bounds[1]-0.01:S.to_crs(K.crs).total_bounds[3]+0.01].to_crs(epsg)
    for m,s in S.groupby('muni'):
        u=shapely.union_all(s.geometry.values); area=s.AREA.sum()/1e6
        kk=Kc.iloc[Kc.sindex.query(u,predicate='intersects')]; ln=shapely.length(shapely.intersection(kk.geometry.values,u))/1000
        b=B[B.muni==m]; d=D[D.muni==m]
        rows.append({'city':city,'muni':m,'pop_area_km2':area,'coverage':b.area.sum()/1e6/area,'height':np.average(b.hb,weights=b.area) if len(b) else np.nan,
                     'nearroad':d['pop'][d.dc<=20].sum()/d['pop'].sum() if d['pop'].sum()>0 else np.nan,'roaddens':ln.sum()/area,'vkt':(ln*kk.vol.values).sum()/area,
                     'dens':R.w[R.muni==m].sum()/area})
    print(city,len(rows),flush=True)
pd.DataFrame(rows).to_csv(OUT,index=False)
