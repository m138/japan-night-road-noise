"""Shares of residents at >= 55/60/65 dB under the allocations D, D1 and D2 (definitions of allocation/allocation.py; D1 and D2 for apartment
buildings only) for every variant of shield_paths.py. The receivers of a building are ranked again for every variant.
Variants *_cal: all sources lowered by the mean increase that first-order reflections cause at the monitoring sites of the regional block
(ordinary roads, site_reflections.py), because the calibration offsets already contain it.
usage: alloc_paths.py <dir of site_reflections_mean.csv> <out csv> 07201 10201 01205 13209 osaka:27115"""
import pandas as pd, numpy as np, glob, sys, os
sys.path.insert(0, os.path.expanduser('~/noise_lib')); import noise_lib as nl
P = os.path.expanduser('~/plateau'); W = os.path.expanduser('~/stepwise/paths_work'); TH = (55, 60, 65); D, OUT = sys.argv[1:3]
M = pd.read_csv(f'{D}/site_reflections_mean.csv', index_col=0)['mean']
V = {'L0': 'no shielding', 'Lu': 'unobstructed sources only', 'Lc10': 'cap 10', 'Lc15': 'cap 15', 'Lc20': 'main', 'Lc25': 'cap 25', 'Ls': 'sides', 'Lsu': 'sides_upper',
     'Lr': 'refl', 'Lr08': 'refl_0.8', 'Lsr': 'sides_refl', 'Lr_cal': 'refl_cal', 'Lsr_cal': 'sides_refl_cal'}
rows = []
for S in sys.argv[3:]:
    c, _, mu = S.partition(':'); R = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(f'{W}/{c}/t_*_rec.parquet'))], ignore_index=True)
    B = pd.read_parquet(f'{P}/alloc/{c}_bldgA.parquet', columns=['gid', 'usage', 'nf', 'pop', 'rec', 'KEY_CODE']); B = B[(B.rec == 1) & (B['pop'] > 0)]
    if mu: B = B[B.KEY_CODE.astype(str).str[:5] == mu]
    u = B.usage.astype(str).str.strip().str.replace('.0', '', regex=False); B = B.assign(apt=(u.isin(['412', '414']) | (B.nf.fillna(1) >= 4)).values); R = R.merge(B[['gid', 'pop', 'apt']], on='gid')
    d = float(M[nl.REG[B.KEY_CODE.astype(str).str[:2].iloc[0]]]); R['Lr_cal'] = R.Lr - d; R['Lsr_cal'] = R.Lsr - d
    R['Lr08'] = np.where(R.Lx > 40, 10 * np.log10(10 ** (R.Lc20.astype(float) / 10) + 0.8 * 10 ** (R.Lx.astype(float) / 10)), R.Lc20)      # walls that reflect 80% of the energy
    for v, name in V.items():
        T = R[['gid', 'len', 'pop', 'apt', v]].sort_values(['gid', v], ascending=[True, False], kind='stable'); g = T.groupby('gid', sort=False); n = g[v].transform('size'); k = np.maximum(np.floor(n / 2), 1); rk = g.cumcount() + 1
        top = np.where(rk == 1, T['pop'], 0.0); half = np.where(rk <= k, T['pop'] / k, 0.0); wall = (T['pop'] * T['len'] / g['len'].transform('sum')).values; a = T.apt.values; L = T[v].values.astype(float)
        r = {'set': S, 'variant': name, 'sources_lowered_dB': d if v.endswith('_cal') else 0.0, 'pop': float(B['pop'].sum())}
        for al, w in (('D', top), ('D1', np.where(a, half, top)), ('D2', np.where(a, wall, top))):
            for t in TH: r[f'{al}_n{t}'] = float(w[L >= t].sum())
        rows.append(r)
X = pd.DataFrame(rows); A = X.drop(columns=['set', 'sources_lowered_dB']).groupby('variant', sort=False).sum().reset_index(); A.insert(0, 'set', 'all'); X = pd.concat([X, A], ignore_index=True)
for al in ('D', 'D1', 'D2'):
    for t in TH: X[f'{al}_p{t}'] = X[f'{al}_n{t}'] / X['pop'] * 100
X.to_csv(OUT, index=False); pd.set_option('display.width', 250); print(X[['set', 'variant', 'sources_lowered_dB'] + [f'{al}_p{t}' for t in TH for al in ('D', 'D1', 'D2')]].round(3).to_string())
