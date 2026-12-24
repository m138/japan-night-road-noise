"""Simple indicators by small area (194 cities): population density and census road length / vehicle-km inside the area, compared with the
national model as ways to select small areas (exposed residents of the facade allocations contained)."""
import pandas as pd, numpy as np, geopandas as gpd, pyogrio, shapely, os
from multiprocessing import Pool
H=os.path.expanduser('~'); SC=os.environ.get('SCREEN',f'{H}/screening').rstrip('/'); X=pd.read_parquet(f'{SC}/smallarea_alloc.parquet')
VC='２４時間自動車類交通量（上下合計）／合計（台）'; OUT=f'{SC}/smallarea_indicators.parquet'
S=pd.read_csv(f'{H}/plateau/cmpAll/smallarea_values.csv',dtype={'KEY_CODE':str,'city':str}); S=S[S.city.isin(set(X.city))&(S.variant=='national')].drop(columns='variant')
KEYS=set(S.KEY_CODE)
def one(pc):
    g=pyogrio.read_dataframe(f'{H}/data/estat_all/shp/r2ka{pc}.shp',columns=['KEY_CODE','HCODE','AREA','JINKO']); g=g[(g.HCODE==8101)&(g.JINKO>0)&g.KEY_CODE.isin(KEYS)]
    if not len(g): return None
    K=gpd.read_parquet(f'{H}/data/geo/traffic_census_2021_converted.parquet',columns=[VC,'geometry']); K=K[~K.geometry.to_wkb().duplicated()]; K['vol']=K[VC].fillna(K[VC].median())
    e=6690 if pc not in ('01','02','46','47') else 6691
    g=g.to_crs(e); b=g.to_crs(K.crs).total_bounds; K=K.cx[b[0]-.01:b[2]+.01,b[1]-.01:b[3]+.01].to_crs(e); G=shapely.make_valid(g.geometry.values)
    i,j=K.sindex.query(G,predicate='intersects'); ln=shapely.length(shapely.intersection(K.geometry.values[j],G[i]))/1000
    r=pd.DataFrame({'KEY_CODE':g.KEY_CODE.values,'km2':g.AREA.values/1e6,'len':np.bincount(i,ln,len(g)),'vkm':np.bincount(i,ln*K.vol.values[j],len(g))}); return r.groupby('KEY_CODE',as_index=False).sum()
if __name__=='__main__':
    if not os.path.exists(OUT):
        with Pool(4) as p: pd.concat([r for r in p.map(one,sorted({k[:2] for k in KEYS}),chunksize=1) if r is not None]).to_parquet(OUT)
    I=pd.read_parquet(OUT); D=S.merge(X.drop(columns='city'),on='KEY_CODE',how='left').merge(I,on='KEY_CODE',how='left'); print(len(D),'no area',D.km2.isna().sum()); D=D.fillna(0)
    p=D['pop'].values; km=np.where(D.km2>0,D.km2,np.inf); rows=[]
    for t in (55,60,65):
        a=D[f'p{t}'].values; R={'A':a,'density':p/km,'road density':D.len/km,'vkm per km2':D.vkm/km}
        N={'A':a*p,'population':p,'vkm per km2 x population':D.vkm/km*p,'road density x population':D.len/km*p}
        for v in ('D','D1','D2'):
            e=D[f'{v}_{t}'].values
            for k,x in R.items():
                o=np.lexsort((-p,-np.asarray(x,float))); m=np.cumsum(p[o])/p.sum()
                for q in (.1,.2,.3): rows.append((t,v,'share, % of residents',k,q,100*e[o][m<=q].sum()/e.sum()))
            for k,x in N.items():
                o=np.lexsort((-p,-np.asarray(x,float)))
                for q in (.1,.2,.3): rows.append((t,v,'number, % of areas',k,q,100*e[o][:int(q*len(o))].sum()/e.sum()))
    T=pd.DataFrame(rows,columns=['t','alloc','basis','key','q','exposed']); T.to_csv(f'{SC}/smallarea_indicator_capture.csv',index=False)
    print(T.pivot_table(index=['basis','key'],columns=['t','alloc','q'],values='exposed').loc[:,lambda d:[c for c in d if c[2]!=.1]].round(0).to_string())
