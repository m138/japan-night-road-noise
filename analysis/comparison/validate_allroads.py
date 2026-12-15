"""roadside accuracy when the estimate at each monitoring point sums (i) the matched section only (as in the paper),
(ii) all sections of the same route within 200 m, (iii) all census sections within 200 m (as in the national run).
Matching and receptor placement as in validate_rev.py (PROFILE=block, SPEED=travel). Energies are stored by road group
(ordinary roads; motorways by type) so that the bias correction can be re-estimated jointly for the all-roads case.
usage: PROFILE=block SPEED=travel validate_allroads.py <data dir> <noise_lib dir> <out.csv>"""
import pandas as pd, numpy as np, geopandas as gpd, shapely, shapely.ops as so, glob, sys, os, unicodedata as ud
sys.path.insert(0,sys.argv[2]); import noise_lib as nl
S=sys.argv[1]; CUT=200.0
prof=nl.get_profile(S)
K=nl.load_sections_rev(f'{S}/geo/traffic_census_2021_converted.parquet').drop_duplicates('id')
SRC=nl.source_table_rev(K,prof,os.environ.get('SPEED','limit'),os.environ.get('GENFLOW','nonsteady'))
K=K.merge(SRC[['id','S','off','ok','grp']],on='id'); K=K[K.ok].reset_index(drop=True)
norm=lambda s: ud.normalize('NFKC',str(s)).replace(' ','').replace('　','')
K['rn']=K.route.map(norm); K['rn0']=K.rn.str.replace(r'[（(].*?[）)]','',regex=True)
K['rtc']=K.rt.astype(str).str[0].where(K.rt.astype(str).str[0].isin(['1','2']),'other'); K['gk']=np.where(K.grp=='mw','mw'+K.rtc,'gen')
def rd(f):
    for e in ('utf-8-sig','cp932'):
        try: return pd.read_csv(f,encoding=e,dtype=str)
        except UnicodeDecodeError: pass
M=pd.concat([rd(f) for f in sorted(glob.glob(f'{S}/tn/**/souon*.csv',recursive=True))]); M.columns=[c.strip() for c in M.columns]
for c in ['longitude','latitude','distance_from_roadway','measure_height','night_leq']: M[c]=pd.to_numeric(M[c],errors='coerce')
M=M.dropna(subset=['longitude','latitude','night_leq']).reset_index(drop=True); M['rn']=M.road1_name.map(norm); M['rn0']=M.rn.str.replace(r'[（(].*?[）)]','',regex=True)
M['pref']=M.pref_code.str.zfill(2)
GK=['gen','mw1','mw2','mwother']; out=[]
for z,mz in M.groupby(M.longitude.map(nl.utm_epsg)):
    Kz=K.to_crs(z); tr=shapely.STRtree(Kz.geometry.values)
    SG=nl.segments(Kz.geometry.values,np.arange(len(Kz))); sgl=shapely.linestrings(np.stack([np.c_[SG.ax,SG.ay],np.c_[SG.bx,SG.by]],axis=1)); st=shapely.STRtree(sgl)
    pts=gpd.GeoSeries(gpd.points_from_xy(mz.longitude,mz.latitude),crs=4326).to_crs(z).values
    pi,ki=tr.query(pts,predicate='dwithin',distance=150)
    df=pd.DataFrame({'pi':pi,'ki':ki}); df['dist']=shapely.distance(pts[pi],Kz.geometry.values[ki])
    df['same']=(Kz.rn.values[ki]==mz.rn.values[pi])|(Kz.rn0.values[ki]==mz.rn0.values[pi])
    df=df[df.same].sort_values('dist').drop_duplicates('pi')
    for r in df.itertuples():
        m=mz.iloc[int(r.pi)]; k=Kz.iloc[int(r.ki)]; geom=k.geometry; p=pts[int(r.pi)]; px,py=shapely.get_x(p),shapely.get_y(p)
        dfr=m.distance_from_roadway if m.distance_from_roadway==m.distance_from_roadway else 0
        dcl=k.carw/2+dfr; q=so.nearest_points(geom,p)[0]; vx,vy=px-q.x,py-q.y; vl=np.hypot(vx,vy) or 1.0
        rx,ry=q.x+vx/vl*dcl,q.y+vy/vl*dcl; h=m.measure_height if m.measure_height==m.measure_height else 1.2
        sj=st.query(shapely.Point(rx,ry),predicate='dwithin',distance=CUT)
        kk=SG.id.values[sj]
        e=nl.seg_energy(SG.ax.values[sj],SG.ay.values[sj],SG.bx.values[sj],SG.by.values[sj],np.full(len(sj),rx),np.full(len(sj),ry),Kz.S.values[kk],Kz.off.values[kk],h)
        same=(Kz.rn.values[kk]==k.rn)|(Kz.rn0.values[kk]==k.rn0); own=kk==int(r.ki); gk=Kz.gk.values[kk]
        so_=np.where(SG.id.values==int(r.ki))[0]   # matched section: all its segments, as in validate_rev.py
        eo=nl.seg_energy(SG.ax.values[so_],SG.ay.values[so_],SG.bx.values[so_],SG.by.values[so_],np.full(len(so_),rx),np.full(len(so_),ry),np.full(len(so_),k.S),np.full(len(so_),k.off),h).sum()
        e=np.where(own,0.0,e); own_e=eo
        row={'pref':m.pref,'year':m.report_year,'point':m.noise_measure_point_code,'jis':m.jis_code,'grp':k.grp,'rt':k.rt,'gk_own':k.gk,'dcl':dcl,'meas':m.night_leq,
             'E_single':own_e,'E_route':own_e+e[same].sum(),'E_all':own_e+e.sum(),'n_sec':len(set(kk)),'n_route':len(set(kk[same]))}
        for g in GK: row[f'E_{g}']=e[gk==g].sum()+(own_e if g==k.gk else 0.0)
        out.append(row)
R=pd.DataFrame(out); R=R[R.E_single>0]; R.to_csv(sys.argv[3],index=False); print('points',len(R))
