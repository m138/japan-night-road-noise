"""Run shield_paths.py on every tile of the listed cities with 4 workers (tiling of facade/tilesA.py; finished tiles are skipped).
The five test areas of Text S4 took less than half an hour. usage: tiles_paths.py 07201 10201 01205 13209 osaka:27115   (city or city:municipality)"""
import sys, os, subprocess, numpy as np, pandas as pd
from multiprocessing import Pool
DX, DY, BX, BY = 0.03, 0.025, 0.004, 0.0032; P = os.path.expanduser('~/plateau'); W = os.path.expanduser('~/stepwise/paths_work'); HERE = os.path.dirname(os.path.abspath(__file__))
def tasks(S):
    C, _, MU = S.partition(':'); d = pd.read_parquet(f'{P}/alloc/{C}_bldgA.parquet', columns=['gid', 'height', 'storeys', 'wkb', 'rec', 'lon', 'lat', 'KEY_CODE'])
    if MU: d['rec'] = np.where(d.KEY_CODE.str[:5] == MU, d.rec, 0)
    ix = np.floor(d.lon / DX).astype(int); iy = np.floor(d.lat / DY).astype(int); key = pd.Series(list(zip(ix, iy))); os.makedirs(f'{W}/{C}/tmp', exist_ok=True); out = []
    for (i, j) in key[d.rec.values == 1].value_counts().index:
        if os.path.exists(f'{W}/{C}/t_{i}_{j}_rec.parquet'): continue
        x0, x1, y0, y1 = i * DX, (i + 1) * DX, j * DY, (j + 1) * DY; inp = f'{W}/{C}/tmp/in_{i}_{j}.parquet'
        d.loc[(d.lon >= x0 - BX) & (d.lon < x1 + BX) & (d.lat >= y0 - BY) & (d.lat < y1 + BY), ['gid', 'height', 'storeys', 'wkb', 'rec']].to_parquet(inp); out.append((C, i, j, inp, x0, x1, y0, y1))
    return out
def run(t):
    C, i, j, inp, *box = t; o = f'{W}/{C}/tmp/o_{i}_{j}'
    with open(f'{W}/{C}/tmp/log_{i}_{j}.txt', 'w') as f:
        r = subprocess.run([sys.executable, f'{HERE}/shield_paths.py', C, inp, f'{P}/src/{C}_sources.parquet', o, *map(str, box)], stdout=f, stderr=subprocess.STDOUT)
    if r.returncode == 0: os.replace(o + '_rec.parquet', f'{W}/{C}/t_{i}_{j}_rec.parquet')
    os.remove(inp); return C, i, j, r.returncode
if __name__ == '__main__':
    T = [t for S in sys.argv[1:] for t in tasks(S)]; print('tiles', len(T), flush=True)
    with Pool(4) as p:
        for k, r in enumerate(p.imap_unordered(run, T)): print(k + 1, len(T), r, flush=True)
    print('ALL DONE', flush=True)
