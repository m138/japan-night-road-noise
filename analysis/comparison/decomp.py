"""Decomposition of the difference between the national estimate and the PLATEAU facade model.
For one city, evaluates the facade model's source set (10 m point sources, motorways 10 m high) WITHOUT screening at
  B  : the national receptors (same points and weights as nat_main), 4 m
  B2 : the centroid of each residential building (building population), 4 m
and records, per residential building, the distance from the footprint and from the centroid to the nearest census section.
usage: decomp.py city facade_file out_dir"""
import pandas as pd, numpy as np, geopandas as gpd, shapely, sys, os, pyproj, itertools, time
from scipy.spatial import cKDTree
city,FF,OUT=sys.argv[1:4]
H=os.path.expanduser('~/plateau'); sys.path.insert(0,f'{H}/code'); import cityinfo
sys.path.insert(0,os.path.expanduser('~/noise_lib')); import noise_lib as nl
pc,munis,epsg,jname=cityinfo.info(city); t0=time.time()
CUT=200.0; HR=4.0
P=pd.read_parquet(f'{H}/src/{city}_sources.parquet'); sx,sy,sw,sh=P.x.values,P.y.values,P.w.values,P.hs.values.astype(float)
tree=cKDTree(np.c_[sx,sy])
def noshield(px,py,CH=20000):
    E=np.zeros(len(px))
    for i0 in range(0,len(px),CH):
        nb=tree.query_ball_point(np.c_[px[i0:i0+CH],py[i0:i0+CH]],CUT); ln=np.fromiter((len(x) for x in nb),int,len(nb))
        if ln.sum()==0: continue
        ri=np.repeat(np.arange(len(nb)),ln); si=np.fromiter(itertools.chain.from_iterable(nb),int,ln.sum())
        d=np.maximum(np.hypot(sx[si]-px[i0+ri],sy[si]-py[i0+ri]),1.0); e=sw[si]/(d*d+(HR-sh[si])**2)
        E[i0:i0+len(nb)]=np.bincount(ri,weights=e,minlength=len(nb))
    return E
# national receptors of the city's small areas, moved to the city CRS
A=pd.read_csv(f'{H}/alloc/{city}_smallareas.csv',dtype={'KEY_CODE':str,'PREF':str,'CITY':str})
R=pd.read_parquet(os.path.expanduser(f'~/out/nat_main/rec_{pc}.parquet')); R=R[R.KEY_CODE.isin(A.KEY_CODE)].reset_index(drop=True)
Z=gpd.read_file(os.path.expanduser(f'~/data/estat_all/shp/r2ka{pc}.shp'),columns=['HCODE','geometry']); Z=Z[Z.HCODE==8101]
z=nl.utm_epsg(Z.to_crs(4326).union_all().centroid.x)
tr=pyproj.Transformer.from_crs(z,epsg,always_xy=True); rx,ry=tr.transform(R.x.values.astype(float),R.y.values.astype(float))
EB=noshield(np.asarray(rx),np.asarray(ry))
R['LB']=np.where(EB>0,10*np.log10(np.maximum(EB,1e-30)),np.nan); R['LA']=np.where(R.E>0,10*np.log10(np.maximum(R.E,1e-30)),np.nan)
R['xc']=np.asarray(rx,dtype=np.float32); R['yc']=np.asarray(ry,dtype=np.float32)
R['kind']=R.KEY_CODE.map(A.set_index('KEY_CODE').kind)
os.makedirs(OUT,exist_ok=True)
R[['KEY_CODE','w','LA','LB','dn','gn','Em','E','xc','yc','kind']].to_parquet(f'{OUT}/{city}_rec.parquet')
# residential buildings: centroid level and distances
B=pd.read_parquet(f'{H}/alloc/{city}_bldgA.parquet',columns=['gid','KEY_CODE','pop','rec','wkb','nf','f0']); B=B[B.rec==1].reset_index(drop=True)
F=pd.read_parquet(FF); B=B.merge(F[['gid','dn','max0_h1','max1_h1']],on='gid',how='left')
for c in ['max0_h1','max1_h1']: B[c]=B[c].fillna(40.0)
trb=pyproj.Transformer.from_crs(6668,epsg,always_xy=True)
gp=shapely.transform(shapely.from_wkb(B.wkb.values),lambda c: np.c_[trb.transform(c[:,0],c[:,1])]); gp=shapely.make_valid(gp)
cen=shapely.centroid(gp); cx,cy=shapely.get_x(cen),shapely.get_y(cen)
E2=noshield(cx,cy); B['LB2']=np.where(E2>0,10*np.log10(np.maximum(E2,1e-30)),np.nan)
K=gpd.read_parquet(f'{H}/src/{city}_sections.parquet'); kt=shapely.STRtree(K.geometry.values)
ii,kk=kt.query_nearest(cen,all_matches=False); B['dc']=np.nan; B.loc[ii,'dc']=shapely.distance(cen[ii],K.geometry.values[kk])
B['area']=shapely.area(gp); B['xc']=cx.astype(np.float32); B['yc']=cy.astype(np.float32)
B.drop(columns=['wkb']).to_parquet(f'{OUT}/{city}_bld.parquet')
print(city,jname,'receptors',len(R),'buildings',len(B),'sources',len(sx),round(time.time()-t0),'s',flush=True)
