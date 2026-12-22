"""Checks of facade_paths.py on simple layouts against values worked out by hand. usage: check_paths.py"""
import math, numpy as np, shapely
import facade_paths as F
from shapely.geometry import box, Polygon
W0 = 1e13; HS = 0.3; HR = 4.0
def corr(d): return 20 + 10 * math.log10(d) if d >= 1 else (5 + 17 * math.asinh(d ** 0.414) if d >= 0 else 0.0)
def lev(dx, dy): return 10 * math.log10(W0 / (dx * dx + dy * dy + (HR - HS) ** 2))
def top(a, d, h): return corr(math.hypot(a, h - HS) + math.hypot(d - a, h - HR) - math.hypot(d, HR - HS))
def run(b, h, core, src, **k):
    g = shapely.make_valid(np.array(b, dtype=object)); x, y = np.array(src, float).T
    R = F.compute(g, np.array(h, float), np.arange(len(g)), np.array(core, bool), x, y, np.full(len(x), W0), np.full(len(x), HS), log=lambda *a: None, **k); return R[R.gid == 0]
def pick(R, L0): r = R[(R.L0 - L0).abs() < 1e-3]; assert len(r) == 1, len(r); return r.iloc[0]
def same(name, a, b): print(f'{name}: {a:.3f} (by hand {b:.3f})'); assert abs(a - b) < 2e-3, name
HOUSE = box(0, 0, 10, 10)          # receiver in the middle of the south wall at (5, -0.3)
# 1. source at (5, -60) behind a box 8 m wide, 6 m deep and 12 m high: over the top and around both sides
r = pick(run([HOUSE, box(1, -32, 9, -26)], [10, 12], [1, 0], [(5, -60)], do_refl=False), lev(0, 59.7)); L = math.hypot(4, 28) + 6 + math.hypot(4, 25.7)
s = corr(math.hypot(L, HR - HS) - math.hypot(59.7, HR - HS)); t = top(31.0, 59.7, 12); same('over the top, capped', r.L0 - r.Lc20, min(t, 20)); same('top and sides', r.L0 - r.Ls, -10 * math.log10(10 ** (-t / 10) + 2 * 10 ** (-s / 10)))
# 2. the same with a neighbor that blocks the western side path
r = pick(run([HOUSE, box(1, -32, 9, -26), box(-20, -50, 3, -35)], [10, 12, 12], [1, 0, 0], [(5, -60)], do_refl=False), lev(0, 59.7)); same('one side blocked', r.L0 - r.Ls, -10 * math.log10(10 ** (-t / 10) + 10 ** (-s / 10)))
# 3. wall across the street at y = -20, source at (12, -8): image source at (12, -32)
r = pick(run([HOUSE, box(-40, -30, 60, -20)], [10, 12], [1, 0], [(12, -8)], do_sides=False), lev(7, 7.7)); same('first-order reflection', r.Lx, lev(7, 31.7))
# 4. U-shaped building with a source behind its west wing: the wing shields the reflection from the opposite wing
U = Polygon([(0, 0), (30, 0), (30, 30), (20, 30), (20, 20), (10, 20), (10, 30), (0, 30)]); r = pick(run([U], [12], [1], [(-20, 25)], do_sides=False), lev(30.3, 0)); same('reflection behind the own wing', r.Lx, lev(60 - 10.3, 0) - 20)
print('all checks passed')
