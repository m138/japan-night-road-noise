"""Ground effect and air absorption (ASJ RTN-Model 2023, Sections 3.3-3.4) as a sensitivity analysis of the revised national model.
As sens_rev.py (main seed, 200 m) but per receptor: E200 (main), E_air (+ air absorption, dense asphalt), E_cg (+ air + ground effect over compacted ground
beyond the carriageway edge), E_gl (+ air + ground effect over grassland). Corrections use the shortest horizontal distance from the segment
(source height 0 m, receptor 4 m, flat terrain, Fig. 3.14a), so they understate the attenuation of oblique paths.
Original docstring: Sensitivity runs for the revised national model (night profile by regional block, measured travel speed).
Same as sens_national.py of the repository, but sources come from noise_lib.get_profile / source_table_rev (PROFILE, SPEED env).
Keeps per-receptor E200, E500, E200_23 (ASJ RTN-Model 2023 non-steady light-vehicle coefficient with its own bias correction), dmin, oncw.
usage: ground_rev.py <data dir> <lib dir> <validation csv> <validation csv ASJ2023> <seed> <cut: 200|500> <out dir> [prefs]"""
import pandas as pd, numpy as np, geopandas as gpd, shapely, sys, glob, os, time
S,LIB,VAL,VAL23,SEED,CUTMAX,OUT=sys.argv[1:8]; PREFS=sys.argv[8].split(',') if len(sys.argv)>8 else None
sys.path.insert(0,LIB); import noise_lib as nl
H=4.0; PER=10; CUTMAX=float(CUTMAX); rng=np.random.default_rng(int(SEED)); os.makedirs(OUT,exist_ok=True)
REG={**{p:'北海道・東北' for p in ['01','02','03','04','05','06','07']},**{p:'関東' for p in ['08','09','10','11','12','13','14']},**{p:'中部' for p in ['15','16','17','18','19','20','21','22','23']},
     **{p:'近畿' for p in ['24','25','26','27','28','29','30']},**{p:'中国・四国' for p in ['31','32','33','34','35','36','37','38','39']},**{p:'九州・沖縄' for p in ['40','41','42','43','44','45','46','47']}}
def bias(f):
    V=pd.read_csv(f,dtype={'pref':str}); V['pref']=V.pref.str.zfill(2)
    bg=V[V.grp=='gen'].groupby(V.pref.map(REG)).err.mean().to_dict(); V['rtc']=V.rt.astype(str).str[0].where(V.rt.astype(str).str[0].isin(['1','2']),'other')
    return bg,V[V.grp=='mw'].groupby('rtc').err.mean().to_dict()
bg18,bm18=bias(VAL); bg23,bm23=bias(VAL23)
print('bias 2018',bg18,bm18,'\nbias 2023',bg23,bm23,flush=True)
prof=nl.get_profile(S); sp=os.environ.get('SPEED','limit')
K=nl.load_sections_rev(f'{S}/geo/traffic_census_2021_converted.parquet')
KK=K.drop_duplicates('id')
nl.LS_NS=82.3; SRC=nl.source_table_rev(KK,prof,sp).set_index('id')
nl.LS_NS=81.4; S23=nl.source_table_rev(KK,prof,sp).set_index('id').S; nl.LS_NS=82.3
SRC['S23']=S23.reindex(SRC.index).values
K=K[K.id.isin(SRC.index[SRC.ok])].dissolve(by='id').reset_index(); K['pref']=K.muni.str[:2]
rtc=K.rt.astype(str).str[0].where(K.rt.astype(str).str[0].isin(['1','2']),'other'); mw=SRC.loc[K.id,'grp'].values=='mw'
b18=np.where(mw,rtc.map(bm18).values,K.pref.map(REG).map(bg18).values); b23=np.where(mw,rtc.map(bm23).values,K.pref.map(REG).map(bg23).values)
K['S']=SRC.loc[K.id,'S'].values*10**(-b18/10); K['S23']=SRC.loc[K.id,'S23'].values*10**(-b23/10)
K['off']=SRC.loc[K.id,'off'].values; K['hw']=K.carw.values/2
K['geometry']=K.geometry.simplify(0.00002)

def dl(d,hw,h=4.0):
    """ASJ RTN-Model 2023 corrections for a path at horizontal distance d from the centre line: air absorption (Eq. 3.30, dense asphalt)
    and ground effect (Eqs. 3.17-3.29) over compacted ground and grassland beyond the carriageway edge (road surface: 0 dB)."""
    d=np.maximum(d,0.5); r=np.hypot(d,h); k=r/1000; air=-5.4*k+0.52*k**2-0.022*k**3
    xg=np.maximum(d-hw,0); H1=np.where(d>0,h*np.minimum(hw,d)/d,0); H2=np.full_like(d,h)
    Ha=np.where(H1+H2>=1.2,(H1+H2)/2,0.6); Ha=np.maximum(Ha,0.6); Z=np.abs(H1-H2)/(2*Ha); rg=xg*r/d
    def g(a,b,c,dd): return a+b*Z+c*Z**2+dd*Z**3
    # compacted ground
    Kc=np.where(Ha<3.0,4.97*Ha-0.472*Ha**2+5.0,1.53*np.sqrt(np.maximum(Ha-2.94,0))+15.3)
    fc=np.where(Z<0.2,2.3,2.3+0.170*(Z-0.2)-1.38*(Z-0.2)**2-0.648*(Z-0.2)**3)
    hz=0.517-0.0592*Z-1.30*Z**2+1.19*Z**3
    rcc=np.where(Ha<1.1,g(18.6,0.946,-32.5,32.2)*1.1**fc*10**((Ha-1.1)*hz),g(18.6,0.946,-32.5,32.2)*Ha**fc)
    # grassland
    Kg=np.where(Ha<1.5,6.98*np.sqrt(np.maximum(Ha-0.537,0))+9.85,np.where(Ha<4.0,2.48*np.sqrt(np.maximum(Ha-1.42,0))+16.0,20.0))
    fg=np.where(Z<0.4,2.3,2.3-0.387*(Z-0.4)+0.920*(Z-0.4)**2-5.47*(Z-0.4)**3)
    rcg=g(23.8,1.69,-38.2,23.3)*Ha**fg
    cg=np.where(rg>=rcc,np.maximum(-Kc*np.log10(np.maximum(rg,1e-6)/rcc),-30),0.0)
    gl=np.where(rg>=rcg,np.maximum(-Kg*np.log10(np.maximum(rg,1e-6)/rcg),-30),0.0)
    return air,cg,gl
for f in sorted(glob.glob(f'{S}/estat_all/shp/r2ka*.shp')):
    pc=os.path.basename(f)[4:6]
    if PREFS and pc not in PREFS: continue
    if os.path.exists(f'{OUT}/rec_{pc}.parquet'): continue
    t0=time.time()
    A=gpd.read_file(f); A=A[A.HCODE==8101][['KEY_CODE','PREF','CITY','JINKO','geometry']]
    A=A.dissolve(by='KEY_CODE',aggfunc={'PREF':'first','CITY':'first','JINKO':'sum'}).reset_index(); A=A[A.JINKO>0]
    z=nl.utm_epsg(A.to_crs(4326).union_all().centroid.x); A=A.to_crs(z)
    n=np.maximum(1,np.round(A.JINKO.values/PER).astype(int)); px=[];py=[];kc=[];pw=[]
    for (key,pop,geom),k in zip(A[['KEY_CODE','JINKO','geometry']].itertuples(index=False),n):
        x0,y0,x1,y1=geom.bounds; got=np.empty((0,2)); tries=0
        while len(got)<k and tries<50:
            m=max(4*(k-len(got)),16); c=np.c_[rng.uniform(x0,x1,m),rng.uniform(y0,y1,m)]
            ins=shapely.contains_xy(geom,c[:,0],c[:,1]); got=np.vstack([got,c[ins]]); tries+=1
        if len(got)==0: rp=geom.representative_point(); got=np.array([[rp.x,rp.y]])
        got=got[:k]; px.append(got[:,0]); py.append(got[:,1]); kc+=[key]*len(got); pw.append(np.full(len(got),pop/len(got)))
    px=np.concatenate(px); py=np.concatenate(py); pw=np.concatenate(pw); kc=np.array(kc)
    pts=shapely.points(px,py); rtree=shapely.STRtree(pts)
    Kz=K.to_crs(z); Kz=Kz[Kz.intersects(shapely.box(*A.total_bounds).buffer(CUTMAX+100))]
    SG=nl.segments(Kz.geometry.values,Kz.id.values); src=Kz.set_index('id')
    E200=np.zeros(len(pts)); Ea=np.zeros(len(pts)); Ecg=np.zeros(len(pts)); Egl=np.zeros(len(pts)); dmin=np.full(len(pts),np.inf); oncw=np.zeros(len(pts),bool)
    for i0 in range(0,len(SG),20000):
        sg=SG.iloc[i0:i0+20000]
        lines=shapely.linestrings(np.stack([np.c_[sg.ax,sg.ay],np.c_[sg.bx,sg.by]],axis=1))
        si,ri=rtree.query(lines,predicate='dwithin',distance=CUTMAX)
        if len(si)==0: continue
        ids=sg.id.values[si]; dist=shapely.distance(lines[si],pts[ri])
        a=(sg.ax.values[si],sg.ay.values[si],sg.bx.values[si],sg.by.values[si],px[ri],py[ri])
        off=src.off.loc[ids].values
        e=nl.seg_energy(*a,src.S.loc[ids].values,off,H); in2=dist<=200; hw=src.hw.loc[ids].values
        np.add.at(E200,ri[in2],e[in2])
        ga,gc,gg=dl(dist,hw)
        np.add.at(Ea,ri[in2],(e*10**(ga/10))[in2]); np.add.at(Ecg,ri[in2],(e*10**((ga+gc)/10))[in2]); np.add.at(Egl,ri[in2],(e*10**((ga+gg)/10))[in2])
        np.minimum.at(dmin,ri,dist); on=dist<hw; oncw[ri[on]]=True
    D=pd.DataFrame({'KEY_CODE':kc,'w':pw,'E200':E200,'E_air':Ea,'E_cg':Ecg,'E_gl':Egl,'dmin':dmin,'oncw':oncw})
    D=D.merge(A[['KEY_CODE','PREF','CITY']],on='KEY_CODE',how='left'); D.to_parquet(f'{OUT}/rec_{pc}.parquet')
    print(pc,'receptors',len(D),round(time.time()-t0),'s',flush=True)
