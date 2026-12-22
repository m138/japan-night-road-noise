"""Increase of the calculated level by first-order reflections at the continuous monitoring sites of the 194 cities (Text S4). The measurements
at these sites set the calibration offsets of the sources, so this mean is already contained in the offsets; alloc_paths.py lowers the sources by it.
Position of a site: its coordinates projected on the centerline of the matched census segment, then moved out by the recorded distance from the
centerline on the side of the coordinates; recorded microphone height. Sites whose coordinates are more than 100 m (or less than 0.5 m) from the
centerline are left out; positions inside a building footprint are flagged and not used in the means.
usage: site_reflections.py ~/out/val_block_travel.csv <out dir>   -> site_reflections.csv, site_reflections_mean.csv (mean increase by block, dB)"""
import pandas as pd, numpy as np, geopandas as gpd, shapely, shapely.ops as so, sys, os, pyproj, time
from multiprocessing import Pool
from scipy.spatial import cKDTree
import facade_paths as F
H = os.path.expanduser('~'); sys.path.insert(0, f'{H}/plateau/code'); import cityinfo
sys.path.insert(0, f'{H}/noise_lib'); import noise_lib as nl
def load(val):
    U = pd.read_csv(f'{H}/results/plateauX/unit_values.csv', dtype={'city': str, 'muni': str}); U = U[U.main & (U.upop >= 1000)]
    P = pd.read_csv(val, dtype={'jis': str, 'sid': str}); P['jis'] = P.jis.str.zfill(5); P['sid'] = P.sid.str.zfill(11)      # 11-digit segment numbers (leading zero in prefectures 01-09)
    P = P[P.jis.isin(set(U.muni))].drop_duplicates(['lon', 'lat', 'sid', 'dcl', 'mh']).reset_index(drop=True); P['idx'] = P.index; P['city'] = P.jis.map(dict(zip(U.muni, U.city))); return P
def city(a):
    c, s = a; epsg = cityinfo.info(c)[2]; tr = pyproj.Transformer.from_crs(6668, epsg, always_xy=True); k = K[K.census.isin(s.sid)].to_crs(epsg); rows = []
    for r, px, py in zip(s.itertuples(), *tr.transform(s.lon.values, s.lat.values)):
        ln = k[k.census == r.sid]
        if len(ln) == 0: continue
        L = shapely.union_all(ln.geometry.values); p = shapely.Point(px, py); q = so.nearest_points(L, p)[0]; d = p.distance(L)
        if 0.5 <= d <= 100: rows.append((r.idx, q.x + (px - q.x) / d * r.dcl, q.y + (py - q.y) / d * r.dcl, d, r.mh))
    if not rows: return []
    S = pd.DataFrame(rows, columns=['idx', 'x', 'y', 'dist_coord', 'mh'])
    B = pd.read_parquet(f'{H}/plateau/alloc/{c}_bldgA.parquet', columns=['height', 'storeys', 'wkb', 'lon', 'lat'])
    B = B[np.isfinite(cKDTree(S[['x', 'y']].values).query(np.c_[tr.transform(B.lon.values, B.lat.values)], distance_upper_bound=330.0)[0])]
    if len(B) == 0: return []
    g = shapely.from_wkb(B.wkb.values); g = shapely.transform(g, lambda a: np.c_[tr.transform(a[:, 0], a[:, 1])]); g = shapely.make_valid(g)
    hb = B.height.where(B.height > 0).fillna(B.storeys.where(B.storeys < 200) * 3.0).fillna(7.0).clip(lower=2.5).values; ok = shapely.area(g) >= 10; g = g[ok]; hb = hb[ok]
    S['in_bldg'] = np.isin(np.arange(len(S)), shapely.STRtree(g).query(shapely.points(S.x.values, S.y.values), predicate='within')[0]); Q = pd.read_parquet(f'{H}/plateau/src/{c}_sources.parquet'); out = []
    for mh, s in S.groupby('mh'):
        R = F.compute(g, hb, np.arange(len(g)), np.zeros(len(g), bool), Q.x.values, Q.y.values, Q.w.values, Q.hs.values.astype(float), do_sides=False, log=lambda *a: None, pts=(s.x.values, s.y.values), hrec=float(mh))
        out.append(s.assign(**{a: R[a].values for a in ('L0', 'Lc20', 'Lx', 'Lr')}))
    return pd.concat(out).to_dict('records')
if __name__ == '__main__':
    VAL, OUT = sys.argv[1:3]; os.makedirs(OUT, exist_ok=True); P = load(VAL); K = gpd.read_parquet(f'{H}/data/geo/traffic_census_2021_converted.parquet', columns=['census', 'geometry']); K = K[K.census.isin(P.sid)]
    print('positions', len(P), flush=True); t = time.time()
    with Pool(4) as p: R = [r for x in p.imap_unordered(city, sorted(P.groupby('city'), key=lambda a: -len(a[1]))) for r in x]
    R = pd.DataFrame(R).merge(P[['idx', 'jis', 'pref', 'city', 'grp', 'dcl']], on='idx').sort_values('idx'); R['increase'] = R.Lr - R.Lc20; R.to_csv(f'{OUT}/site_reflections.csv', index=False)
    R = R[~R.in_bldg]; R['block'] = np.where(R.grp == 'gen', R.pref.map(lambda v: nl.REG[f'{int(v):02d}']), 'expressways'); M = R.groupby('block').increase.agg(['size', 'mean', 'median'])
    M.loc['ordinary roads'] = R[R.grp == 'gen'].increase.agg(['size', 'mean', 'median']); M.to_csv(f'{OUT}/site_reflections_mean.csv'); print(M.round(2), round(time.time() - t), 's')
