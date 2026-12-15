"""Point sources (10 m spacing) for the PLATEAU facade check of the paper, identical in source strength to the national run nat_main:
census 2021 sections, regional-block night profile (PROFILE=block), measured off-peak travel speed (SPEED=travel), non-steady flow on
ordinary roads, bias correction by regional block (ordinary roads) and motorway type, as in national_rev.py.
Lane offsets as in national_rev.py (two lines at +/-off, half the energy each). Motorways (steady flow) are placed 10 m above ground
(elevated, as in the companion facade model); ordinary roads at 0 m. Points on underground expressway sections are flagged (tun=1)
but kept, so that the main comparison uses exactly the national source set.
usage: [CITY_LIST=file] make_sources.py <data dir> <noise_lib dir> <val.csv> <out dir>"""
import pandas as pd, numpy as np, geopandas as gpd, shapely, sys, os, pyproj
S,LIB,VALF,OUT=sys.argv[1:5]; sys.path.insert(0,LIB); import noise_lib as nl
os.environ.setdefault('PROFILE','block'); os.environ.setdefault('SPEED','travel')
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import cityinfo
CL=os.environ.get('CITY_LIST'); CL=open(CL).read().split() if CL else list(cityinfo.LEG)
CITIES={}
for c in CL:
    pc,mu,ep,_=cityinfo.info(c); CITIES[c]=([pc],mu,ep)
REG=nl.REG; STEP=10.0
V=pd.read_csv(VALF,dtype={'pref':str}); V['pref']=V.pref.str.zfill(2)
bias_gen=V[V.grp=='gen'].groupby(V.pref.map(REG)).err.mean().to_dict(); V['rtc']=V.rt.astype(str).str[0].where(V.rt.astype(str).str[0].isin(['1','2']),'other')
bias_mw=V[V.grp=='mw'].groupby('rtc').err.mean().to_dict(); print('bias',bias_gen,bias_mw,flush=True)
prof=nl.get_profile(S)
K=nl.load_sections_rev(f'{S}/geo/traffic_census_2021_converted.parquet')
SRC=nl.source_table_rev(K.drop_duplicates('id'),prof,os.environ['SPEED'],'nonsteady').set_index('id')
K=K[K.id.isin(SRC.index[SRC.ok])].dissolve(by='id').reset_index(); K['pref']=K.muni.str[:2]
rtc=K.rt.astype(str).str[0].where(K.rt.astype(str).str[0].isin(['1','2']),'other'); K['grp']=SRC.loc[K.id,'grp'].values
b=np.where(K.grp.values=='mw',rtc.map(bias_mw).values,K.pref.map(REG).map(bias_gen).fillna(np.mean(list(bias_gen.values()))).values)
K['S']=SRC.loc[K.id,'S'].values*10**(-b/10); K['off']=SRC.loc[K.id,'off'].values; K['hw']=K.carw.values/2
TUN7=pd.read_parquet(os.environ.get('TUNNELS7',os.path.expanduser('~/data/tunnels7.parquet')))
os.makedirs(OUT,exist_ok=True)
_SHP={}; KA=K.to_crs(4326); KAt=shapely.STRtree(KA.geometry.values)
for city,(prefs,munis,epsg) in CITIES.items():
    if os.path.exists(f'{OUT}/{city}_sources.parquet'): continue
    if prefs[0] not in _SHP: _SHP[prefs[0]]=gpd.read_file(f'{S}/estat_all/shp/r2ka{prefs[0]}.shp')
    A=_SHP[prefs[0]]; A=A[(A.HCODE==8101)&((A.PREF+A.CITY).isin(munis))]
    box=shapely.box(*A.to_crs(epsg).total_bounds).buffer(600)
    bb=A.to_crs(4326).total_bounds; sel=KAt.query(shapely.box(bb[0]-0.02,bb[1]-0.02,bb[2]+0.02,bb[3]+0.02))
    Kc=K.iloc[np.sort(sel)].to_crs(epsg); Kc=Kc[Kc.intersects(box)].reset_index(drop=True)
    Kc[['id','rt','route','muni','grp','S','off','hw','carw','geometry']].to_parquet(f'{OUT}/{city}_sections.parquet')
    if city=='tokyo23': tun_sec=(Kc.route.str.contains('中央環状')&Kc.muni.isin(['13104','13109','13110','13113','13114','13116'])).values
    elif city=='osaka': tun_sec=Kc.route.str.contains('淀川左岸').values
    else: tun_sec=np.zeros(len(Kc),bool)
    hs_sec=np.where(Kc.grp.values=='mw',10.0,0.0)
    sx=[];sy=[];sw=[];sh=[];st=[];sid=[]
    for i,(geom,Sv,off) in enumerate(zip(Kc.geometry.values,Kc.S.values,Kc.off.values)):
        for ln in getattr(geom,'geoms',[geom]):
            L=ln.length
            if L<=0: continue
            k=max(1,int(round(L/STEP))); d=(np.arange(k)+0.5)*L/k; dl=L/k
            for o in ([0.0] if off==0 else [off,-off]):
                l2=ln if o==0 else shapely.offset_curve(ln,o)
                if l2.is_empty or l2.geom_type!='LineString': l2=ln
                p=shapely.line_interpolate_point(l2,d*l2.length/L); sx.append(shapely.get_x(p)); sy.append(shapely.get_y(p))
                sw.append(np.full(k,Sv*dl*(1.0 if off==0 else 0.5))); sh.append(np.full(k,hs_sec[i])); st.append(np.full(k,tun_sec[i])); sid.append(np.full(k,i))
    if not sx: sx=sy=sw=sh=st=sid=[np.zeros(0)]
    P=pd.DataFrame({'x':np.concatenate(sx),'y':np.concatenate(sy),'w':np.concatenate(sw),'hs':np.concatenate(sh).astype(np.float32),'tun':np.concatenate(st),'sec':np.concatenate(sid).astype(np.int32)})
    T=TUN7[(TUN7.city==city)&TUN7['class'].isin(['motorway','trunk'])]
    if len(T):
        tr=pyproj.Transformer.from_crs(6668,epsg,always_xy=True)
        tg=shapely.transform(shapely.from_wkb(T.tgeom.values),lambda c: np.c_[tr.transform(c[:,0],c[:,1])]); tt=shapely.STRtree(shapely.buffer(tg,30.0))
        ii,_=tt.query(shapely.points(P.x.values,P.y.values),predicate='intersects'); m=np.zeros(len(P),bool); m[ii]=True; P['tun']=P.tun.values|(m&(P.hs.values>=10))
    P.to_parquet(f'{OUT}/{city}_sources.parquet')
    print(city,'sections',len(Kc),'mw',int((Kc.grp=='mw').sum()),'points',len(P),'tunnel points',int(P.tun.sum()),'pop',int(A.JINKO.sum()),flush=True)
