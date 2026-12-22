"""Facade levels of one tile with the additional paths of facade_paths.py: same buildings, sources, receivers and selection rules as
allocation/shieldD.py (main calculation at 4 m). Called by tiles_paths.py.
usage: shield_paths.py city tile_bldg.parquet sources.parquet out_prefix lon0 lon1 lat0 lat1"""
import pandas as pd, numpy as np, shapely, sys, os, pyproj
import facade_paths as F
sys.path.insert(0, os.path.expanduser('~/plateau/code')); import cityinfo
city, BF, SF, OUTP = sys.argv[1:5]; CORE = [float(v) for v in sys.argv[5:9]]; EPSG = cityinfo.info(city)[2]; CUT = F.CUT
B = pd.read_parquet(BF); tr = pyproj.Transformer.from_crs(6668, EPSG, always_xy=True)
g = shapely.from_wkb(B.wkb.values); g = shapely.transform(g, lambda c: np.c_[tr.transform(c[:, 0], c[:, 1])]); g = shapely.make_valid(g)
hb = B.height.where(B.height > 0).fillna(B.storeys.where(B.storeys < 200) * 3.0).fillna(7.0).clip(lower=2.5).values
ok = shapely.area(g) >= 10; g = g[ok]; hb = hb[ok]; gid = B.gid.values[ok]; isrec = B.rec.values[ok].astype(bool)
cen = shapely.centroid(g); cx, cy = shapely.get_x(cen), shapely.get_y(cen); lon_, lat_ = tr.transform(cx, cy, direction='INVERSE')
core = isrec & (lon_ >= CORE[0]) & (lon_ < CORE[1]) & (lat_ >= CORE[2]) & (lat_ < CORE[3]); print('buildings', len(g), 'receptor buildings', int(core.sum()), flush=True)
def finish(R): R.to_parquet(OUTP + '_rec.parquet'); sys.stdout.flush(); os._exit(0)
if core.sum() == 0: finish(pd.DataFrame({'gid': []}))
P = pd.read_parquet(SF); x0, y0 = cx[core].min() - CUT - 5, cy[core].min() - CUT - 5; x1, y1 = cx[core].max() + CUT + 5, cy[core].max() + CUT + 5
P = P[(P.x >= x0 - 150) & (P.x <= x1 + 150) & (P.y >= y0 - 150) & (P.y <= y1 + 150)]; print('sources', len(P), flush=True)
if len(P) == 0:
    cols = ['L0', 'Lu'] + [f'Lc{c}' for c in F.CAPS] + ['Ls', 'Lsu', 'Lr', 'Lx', 'Lsr']; print('no sources; done')
    finish(pd.DataFrame({'gid': gid[core], 'len': np.float32(10.0), **{c: np.float32(40.0) for c in cols}}))
finish(F.compute(g, hb, gid, core, P.x.values, P.y.values, P.w.values, P.hs.values.astype(float), log=lambda *a: print(*a, flush=True)))
