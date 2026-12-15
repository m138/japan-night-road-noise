"""National nighttime road noise (census roads only) with population-proportional random receptors (1 per ~10 residents)
uniformly placed in each 2020 census small area, 4 m high; no building shielding; bias correction by regional block (ordinary roads)
and by road type (motorways) from the validation file. Receptors that fall on a carriageway are removed (as in v4 of src/noise_national.py).
Sources follow noise_lib.get_profile / source_table_rev: set PROFILE=block SPEED=travel for the main settings of the paper.
PLACE=built moves receptors to building-land cells (sensitivity; BUILDING_CELLS = cells from popalloc_building.py of m138/japan-traffic-no2).
Writes rec_XX.parquet (one row per receptor) and sa_XX.parquet (small-area summaries) for each prefecture.
usage: national_rev.py <data dir> <noise_lib dir> <out dir> <validation csv> [prefs]"""
import pandas as pd, numpy as np, geopandas as gpd, shapely, sys, glob, os, time
sys.path.insert(0,sys.argv[2]); import noise_lib as nl
S=sys.argv[1]; NAT=sys.argv[3]; VALF=sys.argv[4]; PREFS=sys.argv[5].split(',') if len(sys.argv)>5 else None
PLACE=os.environ.get('PLACE','uniform'); SEED=int(os.environ.get('SEED','20261106'))
H=4.0; CUT=200.0; PER=10; rng=None
REG={**{p:'北海道・東北' for p in ['01','02','03','04','05','06','07']},**{p:'関東' for p in ['08','09','10','11','12','13','14']},**{p:'中部' for p in ['15','16','17','18','19','20','21','22','23']},
     **{p:'近畿' for p in ['24','25','26','27','28','29','30']},**{p:'中国・四国' for p in ['31','32','33','34','35','36','37','38','39']},**{p:'九州・沖縄' for p in ['40','41','42','43','44','45','46','47']}}
V=pd.read_csv(VALF,dtype={'pref':str}); V['pref']=V.pref.str.zfill(2); rng=np.random.default_rng(SEED)
bias_gen=V[V.grp=='gen'].groupby(V.pref.map(REG)).err.mean().to_dict(); V['rtc']=V.rt.astype(str).str[0].where(V.rt.astype(str).str[0].isin(['1','2']),'other')
bias_mw=V[V.grp=='mw'].groupby('rtc').err.mean().to_dict()   # v2: road-type-specific motorway correction
print('bias gen by region',{k:round(v,2) for k,v in bias_gen.items()},' mw',{k:round(v,2) for k,v in bias_mw.items()},flush=True)
prof=nl.get_profile(S)
K=nl.load_sections_rev(f'{S}/geo/traffic_census_2021_converted.parquet')
SRC=nl.source_table_rev(K.drop_duplicates('id'),prof,os.environ.get('SPEED','limit'),os.environ.get('GENFLOW','nonsteady')).set_index('id')
K=K[K.id.isin(SRC.index[SRC.ok])].dissolve(by='id').reset_index()
K['pref']=K.muni.str[:2]
rtc=K.rt.astype(str).str[0].where(K.rt.astype(str).str[0].isin(['1','2']),'other')
b=np.where(SRC.loc[K.id,'grp'].values=='mw',rtc.map(bias_mw).values,K.pref.map(REG).map(bias_gen).fillna(np.mean(list(bias_gen.values()))).values)
K['S']=SRC.loc[K.id,'S'].values*10**(-b/10); K['off']=SRC.loc[K.id,'off'].values; K['hw']=K.carw.values/2; K['grp']=SRC.loc[K.id,'grp'].values
K['geometry']=K.geometry.simplify(0.00002)
print('sections',len(K),flush=True)
CELLS=pd.read_parquet(os.environ.get('BUILDING_CELLS',os.path.expanduser('~/data/building_cells.parquet'))) if PLACE=='built' else None
os.makedirs(NAT,exist_ok=True)
files=sorted(glob.glob(f'{S}/estat_all/shp/r2ka*.shp'))
for f in files:
    pc=os.path.basename(f)[4:6]
    if PREFS and pc not in PREFS: continue
    if os.path.exists(f'{NAT}/sa_{pc}.parquet'): continue
    t0=time.time()
    A=gpd.read_file(f); A=A[A.HCODE==8101][['KEY_CODE','PREF','CITY','JINKO','geometry']]
    A=A.dissolve(by='KEY_CODE',aggfunc={'PREF':'first','CITY':'first','JINKO':'sum'}).reset_index(); A=A[A.JINKO>0]
    z=nl.utm_epsg(A.to_crs(4326).union_all().centroid.x); A=A.to_crs(z)
    # receptors
    n=np.maximum(1,np.round(A.JINKO.values/PER).astype(int)); px=[];py=[];kc=[];pw=[]; cells={}
    if PLACE=='built':
        bb=A.to_crs(6668).total_bounds; Cb=CELLS[(CELLS.lon>=bb[0]-.01)&(CELLS.lon<=bb[2]+.01)&(CELLS.lat>=bb[1]-.01)&(CELLS.lat<=bb[3]+.01)]
        Cz=gpd.GeoDataFrame({'lat':Cb.lat.values},geometry=gpd.points_from_xy(Cb.lon,Cb.lat),crs=6668).to_crs(z); Cz=gpd.sjoin(Cz,A[['KEY_CODE','geometry']],predicate='within')
        Cz=pd.DataFrame({'KEY_CODE':Cz.KEY_CODE.values,'ccx':Cz.geometry.x.values,'ccy':Cz.geometry.y.values,'lat':Cz.lat.values}); Cz['dx']=4.5/3600*111320*np.cos(np.radians(Cz.lat)); DY=3/3600*111320
        cells={kk:(g.ccx.values,g.ccy.values,g.dx.values) for kk,g in Cz.groupby('KEY_CODE')}; rb=np.random.default_rng([20261123,int(pc)])
    for (key,pop,geom),k in zip(A[['KEY_CODE','JINKO','geometry']].itertuples(index=False),n):
        if key in cells:
            cx,cy,dx=cells[key]; got=np.empty((0,2)); tries=0
            while len(got)<k and tries<30:
                m=max(4*(k-len(got)),16); j=rb.integers(0,len(cx),m); c=np.c_[cx[j]+rb.uniform(-.5,.5,m)*dx[j],cy[j]+rb.uniform(-.5,.5,m)*DY]
                ins=shapely.contains_xy(geom,c[:,0],c[:,1]); got=np.vstack([got,c[ins]]); tries+=1
            if len(got)<k: j=rb.integers(0,len(cx),k-len(got)); got=np.vstack([got,np.c_[cx[j],cy[j]]])
            got=got[:k]; px.append(got[:,0]); py.append(got[:,1]); kc+= [key]*len(got); pw.append(np.full(len(got),pop/len(got))); continue
        x0,y0,x1,y1=geom.bounds; got=np.empty((0,2)); tries=0
        prep=shapely.prepared.prep(geom) if hasattr(shapely,'prepared') else None
        while len(got)<k and tries<50:
            m=max(4*(k-len(got)),16); c=np.c_[rng.uniform(x0,x1,m),rng.uniform(y0,y1,m)]
            ins=shapely.contains_xy(geom,c[:,0],c[:,1]); got=np.vstack([got,c[ins]]); tries+=1
        if len(got)==0: rp=geom.representative_point(); got=np.array([[rp.x,rp.y]])
        got=got[:k]; px.append(got[:,0]); py.append(got[:,1]); kc+= [key]*len(got); pw.append(np.full(len(got),pop/len(got)))
    px=np.concatenate(px); py=np.concatenate(py); pw=np.concatenate(pw); kc=np.array(kc)
    # sections near this prefecture
    box=shapely.box(*A.total_bounds).buffer(CUT+100)
    Kz=K.to_crs(z); Kz=Kz[Kz.intersects(box)]
    # v4: remove receptors on a carriageway and re-divide the small-area population among the rest
    pts=shapely.points(px,py); ktree=shapely.STRtree(Kz.geometry.values)
    pi,ki=ktree.query(pts,predicate='dwithin',distance=float(np.nanmax(Kz.hw.values)))
    on=np.zeros(len(pts),bool); hit=shapely.distance(pts[pi],Kz.geometry.values[ki])<Kz.hw.values[ki]; on[pi[hit]]=True
    R0=pd.DataFrame({'k':kc,'on':on}); allon=R0.groupby('k').on.transform('all').values; keep=~on|allon
    n_on=int(on.sum()); p_on=pw[on].sum()
    px,py,kc=px[keep],py[keep],kc[keep]; tot=A.set_index('KEY_CODE').JINKO; cnt=pd.Series(kc).value_counts()
    pw=(pd.Series(kc).map(tot)/pd.Series(kc).map(cnt)).values
    pts=shapely.points(px,py); rtree=shapely.STRtree(pts); ktree=shapely.STRtree(Kz.geometry.values)
    SG=nl.segments(Kz.geometry.values,Kz.id.values); src=Kz.set_index('id')
    E=np.zeros(len(pts)); Em=np.zeros(len(pts)); ismw=(src.grp=='mw')
    for i0 in range(0,len(SG),20000):
        sg=SG.iloc[i0:i0+20000]
        lines=shapely.linestrings(np.stack([np.c_[sg.ax,sg.ay],np.c_[sg.bx,sg.by]],axis=1))
        si,ri=rtree.query(lines,predicate='dwithin',distance=CUT)
        if len(si)==0: continue
        e=nl.seg_energy(sg.ax.values[si],sg.ay.values[si],sg.bx.values[si],sg.by.values[si],px[ri],py[ri],
                        src.S.loc[sg.id.values[si]].values,src.off.loc[sg.id.values[si]].values,H)
        np.add.at(E,ri,e); np.add.at(Em,ri,e*ismw.loc[sg.id.values[si]].values)
    ni,nk=ktree.query_nearest(pts,max_distance=2000,return_distance=False,all_matches=False)
    dn=np.full(len(pts),np.nan); dn[ni]=shapely.distance(pts[ni],Kz.geometry.values[nk])
    gn=np.full(len(pts),'',dtype=object); gn[ni]=Kz.grp.values[nk]
    pd.DataFrame({'KEY_CODE':kc,'w':pw.astype(np.float32),'E':E,'Em':Em,'dn':dn.astype(np.float32),'gn':gn.astype(str),'x':px.astype(np.float32),'y':py.astype(np.float32)}).to_parquet(f'{NAT}/rec_{pc}.parquet')
    Ln=np.where(E>0,10*np.log10(np.maximum(E,1e-30)),np.nan)
    D=pd.DataFrame({'KEY_CODE':kc,'w':pw,'Ln':Ln})
    D['w45']=D.w*(D.Ln>=45); D['w50']=D.w*(D.Ln>=50); D['w55']=D.w*(D.Ln>=55); D['w60']=D.w*(D.Ln>=60); D['w65']=D.w*(D.Ln>=65); D['wL']=D.w*np.clip(np.nan_to_num(D.Ln,nan=40),40,None)
    out=D.groupby('KEY_CODE')[['w','w45','w50','w55','w60','w65','wL']].sum().reset_index()
    out=out.merge(A[['KEY_CODE','PREF','CITY','JINKO']],on='KEY_CODE')
    out.to_parquet(f'{NAT}/sa_{pc}.parquet')
    print(pc,'smallareas',len(A),'receptors',len(pts),'removed_on_carriageway',n_on,'pop_share_removed',round(p_on/A.JINKO.sum(),4),'sections',len(Kz),'segments',len(SG),' share>=60',round(out.w60.sum()/out.w.sum(),3),round(time.time()-t0),'s',flush=True)
