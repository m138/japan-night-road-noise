"""Allocate the 2020 census small-area population to PLATEAU residential buildings by residential floor area (facade check).
Residential = usage 411 (detached house) and 412 (apartment): footprint x storeys; 413-415 (house or apartment with shop/workshop):
footprint x (storeys - 1), at least one storey. Storeys: storeysAboveGround, else measured height / 3, else 1. Buildings < 10 m2 are skipped.
Small areas with residents but no residential building fall back to buildings of unknown use (461 or missing), then to all buildings;
areas with no building at all are kept for the national receptors (kind 'none').
usage: alloc.py city <data dir> <out dir>"""
import pandas as pd, numpy as np, geopandas as gpd, shapely, sys, glob, os, pyproj
city,S,OUT=sys.argv[1:4]
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import cityinfo
pc,munis,epsg,_=cityinfo.info(city)
fs=sorted(glob.glob(os.path.expanduser(f'~/plateau/bldg/{city}/pq/*.parquet'))); D=pd.concat([pd.read_parquet(f) for f in fs],ignore_index=True)
n0=len(D); D=D.drop_duplicates('gid').reset_index(drop=True); print(city,'files',len(fs),'rows',n0,'unique',len(D),flush=True)
g=shapely.from_wkb(D.wkb.values); tr=pyproj.Transformer.from_crs(6668,epsg,always_xy=True)
gp=shapely.make_valid(shapely.transform(g,lambda c: np.c_[tr.transform(c[:,0],c[:,1])])); D['area']=shapely.area(gp)
c=shapely.centroid(g); D['lon']=shapely.get_x(c); D['lat']=shapely.get_y(c)
D['storeys']=D.storeys.where((D.storeys>0)&(D.storeys<200)); D['height']=D.height.where((D.height>0)&(D.height<700))
fl=D.storeys.fillna(np.round(D.height/3.0)).fillna(1).clip(lower=1); D['floors']=fl
u=D.usage.astype(str).str.strip(); D['ucls']=np.select([u.isin(['411','412']),u.isin(['413','414','415']),u.isin(['461','None','nan',''])|D.usage.isna()],['res','mix','unk'],'non')
D.loc[D.area<10,'ucls']='small'
D['nf']=np.where(D.ucls=='res',fl,np.where(D.ucls=='mix',np.maximum(fl-1,1),0)); D['f0']=np.where((D.ucls=='mix')&(fl>1),2,1)   # residential floors and first residential floor
A=gpd.read_file(f'{S}/estat_all/shp/r2ka{pc}.shp'); A=A[(A.HCODE==8101)&((A.PREF+A.CITY).isin(munis))]
A=A.dissolve(by='KEY_CODE',aggfunc={'PREF':'first','CITY':'first','JINKO':'sum','SETAI':'sum'}).reset_index().to_crs(epsg)
rp=shapely.point_on_surface(gp); tree=shapely.STRtree(A.geometry.values); i,j=tree.query(rp,predicate='within')
D['KEY_CODE']=None; D.loc[i,'KEY_CODE']=A.KEY_CODE.values[j]; inside=D.KEY_CODE.notna()
print('buildings inside city small areas',int(inside.sum()),'of',len(D),flush=True)
D['wres']=np.where(D.ucls.isin(['res','mix']),D.area*D.nf,0.0); D['wunk']=np.where(D.ucls=='unk',D.area*fl,0.0); D['wall']=np.where(D.ucls!='small',D.area*fl,0.0)
Gk=D[inside].groupby('KEY_CODE')[['wres','wunk','wall']].sum()
A=A.join(Gk,on='KEY_CODE').fillna({'wres':0,'wunk':0,'wall':0})
A['kind']=np.select([A.JINKO<=0,A.wres>0,A.wunk>0,A.wall>0],['nopop','res','unk','all'],'none')
kind=D.KEY_CODE.map(A.set_index('KEY_CODE').kind); col=kind.map({'res':'wres','unk':'wunk','all':'wall'})
w=np.select([col=='wres',col=='wunk',col=='wall'],[D.wres,D.wunk,D.wall],0.0); D['w']=np.where(inside,w,0.0)
tot=D.groupby('KEY_CODE').w.transform('sum'); D['pop']=np.where(D.w>0,D.w/tot*D.KEY_CODE.map(A.set_index('KEY_CODE').JINKO),0.0)
D.loc[(kind!='res')&(D.w>0),'nf']=D.loc[(kind!='res')&(D.w>0),'floors']; D.loc[(kind!='res')&(D.w>0),'f0']=1
D['kind']=kind.fillna('outside'); D['rec']=(D['pop']>0).astype(np.int8)
os.makedirs(OUT,exist_ok=True)
D[['gid','height','storeys','usage','ucls','floors','nf','f0','area','lon','lat','KEY_CODE','kind','pop','rec','wkb']].to_parquet(f'{OUT}/{city}_bldgA.parquet')
A.drop(columns='geometry').to_csv(f'{OUT}/{city}_smallareas.csv',index=False)
P=A.groupby('kind').JINKO.sum(); fa=D[inside&(D.ucls!='small')].groupby('ucls').apply(lambda x:(x.area*x.floors).sum());
print(city,'population',int(A.JINKO.sum()),'by allocation kind',(P/P.sum()).round(4).to_dict(),' floor area share by use',(fa/fa.sum()).round(3).to_dict(),
      ' receptor buildings',int(D.rec.sum()),' allocated pop',round(D['pop'].sum()),flush=True)
