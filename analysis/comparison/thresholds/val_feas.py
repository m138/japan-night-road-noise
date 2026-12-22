"""Feasibility of a PLATEAU check at the roadside monitoring points: points in the 320 units at >= 20 m from the
centre line; position consistency (distance from the coordinates to the census section vs the reported distance) and whether a PLATEAU
building lies on the straight line from the point to the nearest centre line point."""
import os
import pandas as pd, numpy as np, geopandas as gpd, shapely, sys, glob
sys.path.insert(0,os.path.expanduser('~/plateau/code')); import cityinfo
U=pd.read_csv(os.path.expanduser('~/results/plateauX/unit_values.csv'),dtype={'city':str,'muni':str}); U=U[U.main&(U.upop>=1000)]
P=pd.read_csv(os.path.expanduser('~/out/val_block_travel.csv'),dtype={'jis':str,'sid':str}); P['jis']=P.jis.str.zfill(5)
P['sid']=P.sid.str.zfill(11)   # 11-digit segment numbers (leading zero in prefectures 01-09)
P=P[P.jis.isin(set(U.muni))]; print('records in the 320 units',len(P)); P=P[P.dcl>=20].reset_index(drop=True)
P['city']=P.jis.map(dict(zip(U.muni,U.city)))
K=gpd.read_parquet(os.path.expanduser('~/data/geo/traffic_census_2021_converted.parquet'),columns=['census','geometry'])
out=[]
for city,g in P.groupby('city'):
    epsg=cityinfo.info(city)[2]; B=pd.read_parquet(os.path.expanduser(f'~/plateau/alloc/{city}_bldgA.parquet'),columns=['wkb','lon','lat','height'])
    pts=gpd.GeoSeries(gpd.points_from_xy(g.lon,g.lat),crs=6668).to_crs(epsg).values
    k=K[K.census.isin(g.sid)].to_crs(epsg)
    bx=B[(B.lon>g.lon.min()-0.01)&(B.lon<g.lon.max()+0.01)&(B.lat>g.lat.min()-0.01)&(B.lat<g.lat.max()+0.01)]
    import pyproj; tr=pyproj.Transformer.from_crs(6668,epsg,always_xy=True)
    bg=shapely.transform(shapely.from_wkb(bx.wkb.values),lambda c: np.c_[tr.transform(c[:,0],c[:,1])]); bg=shapely.make_valid(bg); tree=shapely.STRtree(bg)
    for (i,r),p in zip(g.iterrows(),pts):
        ln=k[k.census==r.sid]
        if len(ln)==0: out.append({'idx':i,'found_section':False}); continue
        L=shapely.union_all(ln.geometry.values); q=shapely.ops.nearest_points(L,p)[0] if hasattr(shapely,'ops') else None
        import shapely.ops as so; q=so.nearest_points(L,p)[0]; seg=shapely.LineString([p,q]); d=p.distance(L)
        hit=tree.query(seg,predicate='intersects'); inside=tree.query(p,predicate='within')
        out.append({'idx':i,'found_section':True,'dist_to_section':d,'n_bldg_between':len(set(hit)-set(inside)),'point_in_bldg':len(inside)>0})
O=pd.DataFrame(out).set_index('idx'); P=P.join(O)
P['consistent5']=(P.dist_to_section-P.dcl).abs()<=5
print(P.groupby('grp').agg(n=('sid','size'),found=('found_section','sum'),consistent5=('consistent5','sum'),bldg_between=('n_bldg_between',lambda s:(s>0).sum()),in_bldg=('point_in_bldg','sum')))
print(P.groupby(['grp',pd.cut(P.dcl,[20,30,50,1e9],right=False)],observed=True).agg(n=('sid','size'),consistent5=('consistent5','sum'),both=('n_bldg_between',lambda s:((s>0)&P.loc[s.index,'consistent5']).sum())))
P['between_and_consistent']=(P.n_bldg_between>0)&P.consistent5; print('building between and distance consistent:',P.groupby('grp').between_and_consistent.sum().to_dict())
os.makedirs('res',exist_ok=True); P.to_csv('res/validation_feasibility_20m.csv',index=False)
