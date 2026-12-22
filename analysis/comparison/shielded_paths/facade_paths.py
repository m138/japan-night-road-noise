"""Facade levels at 4 m with additional propagation paths (sensitivity of the allocation of residents among facades, Tables S11c and S11d).

Main calculation (identical to allocation/shieldD.py): point sources every 10 m, LA = LWA - 8 - 20 log r, diffraction over the top of the single
building with the largest ASJ RTN-Model 2018 correction on the source-receiver line (thin barrier at the point of the line nearest to the
building centroid), capped at 20 dB.

Variants
  caps  : caps of 10, 15 and 25 dB instead of 20 dB, and sources with an unobstructed line only.
  sides : diffraction around the two sides of the building with the largest correction, summed in energy with diffraction over its top; the total
          attenuation is capped at 20 dB. A side path is the shortest path around the convex hull of the footprint (same diffraction correction,
          path length difference in three dimensions with the height changing linearly along the path). A source or receiver in a recess of the
          building (inside the hull) is first moved to the nearest point of the hull; without a free line to that point there is no side path.
          Ls  : a side path is dropped when one of its two free segments crosses another building that is higher than the path
          Lsu : upper bound; side paths are never dropped and are added to the diffraction over the top after its cap of 20 dB
  refl  : first-order specular reflections from building walls (image method, energy reflection coefficient RHO; a reflection is counted when
          the specular point lies on the wall and below its top). Walls within RW meters of the receiver whose midpoint (wall pieces of about
          10 m) is visible from the receiver; the reflected path is shielded like a direct path (largest single building crossing either leg,
          capped at 20 dB). The reflecting building itself shields only where a leg passes more than 1 m inside its footprint (another wing).
          Lr  : main + reflections      Lsr : sides (Ls) + reflections
Sides and reflections are calculated for receivers whose level without shielding is L0MIN dB or higher (the others cannot reach 55 dB).
Columns per receiver: gid, len, L0 (no shielding), Lu (unobstructed sources only), Lc10, Lc15, Lc20 (main), Lc25, Ls, Lsu, Lr, Lx (reflections
only), Lsr.
"""
import numpy as np, pandas as pd, shapely, time
from scipy.spatial import cKDTree

CUT = 200.0; CAP = 20.0; CAPS = (10, 15, 20, 25)
K = 16            # hull vertices kept per building
SIDE_MAX = 40.0   # side paths are followed when the detour via a single hull vertex is below this on one side (m); beyond it they add < 0.25 dB
RW = 100.0        # reflecting walls within this distance of the receiver (m)
RHO = 1.0         # energy reflection coefficient of walls
L0MIN = 49.0      # sides and reflections are calculated for receivers with an unshielded level of at least this (dB)
EPS = 1e-9
SMALL = 2e-5      # see the sides block


def dif(delta):
    """ASJ RTN-Model 2018 diffraction correction (dB, positive = attenuation), without cap."""
    out = np.zeros(len(delta)); m = delta >= 1; out[m] = 20 + 10 * np.log10(delta[m]); m2 = (delta >= 0) & (delta < 1); out[m2] = 5 + 17.0 * np.arcsinh(delta[m2] ** 0.414)
    m3 = (delta < 0) & (delta > -0.073); out[m3] = np.minimum(5, np.maximum(0, 5 - 17.0 * np.arcsinh(np.abs(delta[m3]) ** 0.414))); return out


def hull_table(g):
    """Convex hull vertices of every footprint, counter-clockwise, padded to K (NaN); hulls with more vertices use the minimum rotated rectangle."""
    n = len(g); V = np.full((n, K, 2), np.nan); M = np.zeros((n, K), bool)
    H = shapely.convex_hull(g)
    for i in range(n):
        h = H[i]
        if h.geom_type != 'Polygon' or h.is_empty: continue
        c = np.asarray(shapely.geometry.polygon.orient(h, 1.0).exterior.coords)[:-1]
        if len(c) > K:
            h = shapely.simplify(h, 0.5); c = np.asarray(shapely.geometry.polygon.orient(h, 1.0).exterior.coords)[:-1]
        if len(c) > K:
            h = shapely.minimum_rotated_rectangle(H[i]); c = np.asarray(shapely.geometry.polygon.orient(h, 1.0).exterior.coords)[:-1]
        V[i, :len(c)] = c; M[i, :len(c)] = True
    return V, M


def inside_hull(P, V, M):
    """True where point P (n,2) lies inside or on the counter-clockwise convex polygon V (n,K,2) with mask M."""
    cnt = M.sum(1); nxt = (np.arange(K)[None, :] + 1) % np.maximum(cnt, 1)[:, None]
    Vn = np.take_along_axis(V, nxt[:, :, None].repeat(2, 2), 1)
    cr = (Vn[:, :, 0] - V[:, :, 0]) * (P[:, None, 1] - V[:, :, 1]) - (Vn[:, :, 1] - V[:, :, 1]) * (P[:, None, 0] - V[:, :, 0])
    return np.where(M, cr >= -1e-6, True).all(1) & (cnt >= 3)


def to_hull(P, V, M):
    """Nearest point of the hull boundary (moved 1 cm outward) to each point P inside the hull."""
    cnt = M.sum(1); nxt = (np.arange(K)[None, :] + 1) % np.maximum(cnt, 1)[:, None]; Vn = np.take_along_axis(V, nxt[:, :, None].repeat(2, 2), 1)
    ex = Vn[:, :, 0] - V[:, :, 0]; ey = Vn[:, :, 1] - V[:, :, 1]; l2 = np.maximum(ex * ex + ey * ey, 1e-12)
    t = np.clip(((P[:, None, 0] - V[:, :, 0]) * ex + (P[:, None, 1] - V[:, :, 1]) * ey) / l2, 0, 1); qx = V[:, :, 0] + t * ex; qy = V[:, :, 1] + t * ey
    D = np.where(M, np.hypot(P[:, None, 0] - qx, P[:, None, 1] - qy), np.inf); j = D.argmin(1); i = np.arange(len(P)); l = np.sqrt(l2[i, j])
    return np.c_[qx[i, j] + 0.01 * ey[i, j] / l, qy[i, j] - 0.01 * ex[i, j] / l]


def side_path(S, R, V, M, sign):
    """Shortest path from S to R around the convex polygon on one side (sign=+1 left of S->R, -1 right).
    Returns the two-dimensional length, and the first and last hull vertex of the path (S or R itself when the side has no vertex)."""
    n = len(S); c = S.copy(); L = np.zeros(n); first = np.full((n, 2), np.nan); last = S.copy()
    u = R - c
    cr = sign * (u[:, None, 0] * (V[:, :, 1] - c[:, None, 1]) - u[:, None, 1] * (V[:, :, 0] - c[:, None, 0]))
    rem = M & (cr > EPS); act = rem.any(1)
    for _ in range(K):
        idx = np.where(act)[0]
        if len(idx) == 0: break
        cc = c[idx]; uu = R[idx] - cc; VV = V[idx]; rr = rem[idx]
        dx = VV[:, :, 0] - cc[:, None, 0]; dy = VV[:, :, 1] - cc[:, None, 1]
        crs = sign * (uu[:, None, 0] * dy - uu[:, None, 1] * dx); dt = uu[:, None, 0] * dx + uu[:, None, 1] * dy
        th = np.where(rr & (crs > EPS), np.arctan2(crs, dt), -1.0)
        j = th.argmax(1); go = th[np.arange(len(idx)), j] > 0
        ii = idx[go]; vj = VV[go, j[go]]
        L[ii] += np.hypot(vj[:, 0] - c[ii, 0], vj[:, 1] - c[ii, 1])
        nf = np.isnan(first[ii, 0]); first[ii[nf]] = vj[nf]; last[ii] = vj; c[ii] = vj
        rem[ii, j[go]] = False
        u2 = R[ii] - vj; Vi = V[ii]
        rem[ii] &= sign * (u2[:, None, 0] * (Vi[:, :, 1] - vj[:, None, 1]) - u2[:, None, 1] * (Vi[:, :, 0] - vj[:, None, 0])) > EPS
        act[idx[~go]] = False; act[ii] = rem[ii].any(1)
    L += np.hypot(R[:, 0] - c[:, 0], R[:, 1] - c[:, 1])
    nf = np.isnan(first[:, 0]); first[nf] = R[nf]; last[nf] = S[nf]
    return L, first, last


class Crosser:
    """Buildings crossed by line segments: bounding-box tree, circle prefilter and exact test on prepared footprints (as in shieldD.py)."""
    def __init__(self, g):
        self.g = g; self.tree = shapely.STRtree(g); shapely.prepare(g); b = shapely.bounds(g)
        self.core = shapely.buffer(g, -1.0); shapely.prepare(self.core)
        self.BCX = (b[:, 0] + b[:, 2]) / 2; self.BCY = (b[:, 1] + b[:, 3]) / 2; self.BR2 = (np.hypot(b[:, 2] - b[:, 0], b[:, 3] - b[:, 1]) / 2 + 1e-3) ** 2

    def seg(self, X0, Y0, X1, Y1):
        """Pairs (segment index, building index) for straight segments."""
        lines = shapely.linestrings(np.stack([np.c_[X0, Y0], np.c_[X1, Y1]], axis=1)); q, bj = self.tree.query(lines)
        DX = X1 - X0; DY = Y1 - Y0; L2 = np.maximum(DX * DX + DY * DY, 1e-12)
        px = self.BCX[bj] - X0[q]; py = self.BCY[bj] - Y0[q]; ux = DX[q]; uy = DY[q]; t = np.clip((px * ux + py * uy) / L2[q], 0.0, 1.0); px -= t * ux; py -= t * uy
        keep = px * px + py * py <= self.BR2[bj]; q, bj = q[keep], bj[keep]
        mm = shapely.intersects(self.g[bj], lines[q]); return q[mm], bj[mm]

    def seg_refl(self, X0, Y0, X1, Y1, own):
        """As seg, but the reflecting building own[i] of segment i counts only where the segment passes more than 1 m inside its footprint."""
        q, bj = self.seg(X0, Y0, X1, Y1); same = np.where(bj == own[q])[0]; keep = np.ones(len(q), bool)
        if len(same):
            ln = shapely.linestrings(np.stack([np.c_[X0[q[same]], Y0[q[same]]], np.c_[X1[q[same]], Y1[q[same]]]], axis=1)); keep[same] = shapely.intersects(self.core[bj[same]], ln)
        return q[keep], bj[keep]

    def inner(self, X0, Y0, X1, Y1, b):
        """True where segment i passes more than 1 m inside the footprint of building b[i]."""
        return shapely.intersects(self.core[b], shapely.linestrings(np.stack([np.c_[X0, Y0], np.c_[X1, Y1]], axis=1)))


def compute(g, hb, gid, core, sx, sy, sw, sh, do_sides=True, do_refl=True, log=print, chunk=2000, stats=None, pts=None, hrec=4.0):
    """g: valid footprints in a projected CRS (m), hb: heights, gid: ids, core: buildings that get receivers; sources sx, sy, sw (energy
    weight), sh (height); hrec: receiver height. pts = (x, y): use these positions instead of facade receivers (gid = position number).
    Returns the per-receiver table."""
    cen = shapely.centroid(g); cx, cy = shapely.get_x(cen), shapely.get_y(cen)
    gs = shapely.simplify(g, 0.7); rx = []; ry = []; rb = []; rl = []
    wax = []; way = []; wex = []; wey = []; wb = []
    for i in range(len(g)):
        p = gs[i]
        for poly in getattr(p, 'geoms', [p]):
            if poly.geom_type != 'Polygon' or poly.is_empty: continue
            c = np.asarray(shapely.geometry.polygon.orient(poly, 1.0).exterior.coords); a = c[:-1]; e = c[1:] - a; L = np.hypot(e[:, 0], e[:, 1])
            for (ax, ay), (ex, ey), l in zip(a, e, L):
                if l < 2.0: continue
                k = max(1, int(round(l / 10.0))); nx, ny = ey / l, -ex / l
                if core[i]:
                    for t in (np.arange(k) + 0.5) / k: rx.append(ax + ex * t + nx * 0.3); ry.append(ay + ey * t + ny * 0.3); rb.append(i); rl.append(l / k)
                if do_refl:
                    for t in range(k): wax.append(ax + ex * t / k); way.append(ay + ey * t / k); wex.append(ex / k); wey.append(ey / k); wb.append(i)
    if pts is not None: rx, ry = pts; rb = np.zeros(len(rx), int); rl = np.ones(len(rx))
    rx = np.array(rx); ry = np.array(ry); rb = np.array(rb, dtype=int); rl = np.array(rl, dtype=np.float32); log('receptors', len(rx))
    nr = len(rx); X = Crosser(g); st = cKDTree(np.c_[sx, sy])
    E0 = np.zeros(nr); E1 = np.zeros(nr); EC = {c: np.zeros(nr) for c in CAPS if c != CAP}; EU = np.zeros(nr); ES = np.zeros(nr); ESU = np.zeros(nr); ER = np.zeros(nr)
    capr = np.maximum(hb[rb] - 1.5, 4.0) if pts is None else np.full(nr, 99.0); dmin = 0.5 if pts is None else 0.1; t0 = time.time(); nray = 0
    S_ = dict(pairs=0, shielded=0, side_exact=0, side_skipped_inside=0, refl_receivers=0, refl_walls=0, refl_paths=0)
    if do_sides: HV, HM = hull_table(g)
    if do_refl:
        wax = np.array(wax); way = np.array(way); wex = np.array(wex); wey = np.array(wey); wb = np.array(wb, dtype=int); wl = np.hypot(wex, wey)
        wnx = wey / wl; wny = -wex / wl; wmx = wax + wex / 2; wmy = way + wey / 2; wt = cKDTree(np.c_[wmx, wmy]); log('wall pieces', len(wax))
    for i0 in range(0, nr, chunk):
        i1 = min(i0 + chunk, nr)
        nb = st.query_ball_point(np.c_[rx[i0:i1], ry[i0:i1]], CUT); ln = np.array([len(x) for x in nb])
        if ln.sum() == 0: continue
        ri = np.repeat(np.arange(i0, i1), ln); si = np.concatenate([np.asarray(x, dtype=int) for x in nb if len(x)])
        dx = sx[si] - rx[ri]; dy = sy[si] - ry[ri]; d = np.maximum(np.hypot(dx, dy), 1.0); nray += len(ri)
        q, bj = X.seg(sx[si], sy[si], rx[ri], ry[ri])
        HR = np.minimum(hrec, capr[ri]); hsr = sh[si]; e = sw[si] / (d * d + (HR - hsr) ** 2); np.add.at(E0, ri, e); att = np.zeros(len(ri))
        if len(q):
            a = np.clip(((cx[bj] - sx[si[q]]) * (-dx[q]) + (cy[bj] - sy[si[q]]) * (-dy[q])) / d[q], 1.0, np.maximum(d[q] - 0.5, 1.0)); h = hb[bj]; hs = hsr[q]
            HQ = HR[q]; delta = np.hypot(a, h - hs) + np.hypot(d[q] - a, h - HQ) - np.hypot(d[q], HQ - hs); delta = np.where(h > hs + (HQ - hs) * a / d[q], delta, -1.0)
            val = dif(delta); np.maximum.at(att, q, val)
        e1 = e * 10 ** (-np.minimum(att, CAP) / 10); np.add.at(E1, ri, e1); np.add.at(EU, ri, e * (att <= 0))
        for c in EC: np.add.at(EC[c], ri, e * 10 ** (-np.minimum(att, c) / 10))
        S_['pairs'] += len(ri); S_['shielded'] += int((att > 0).sum())
        # ---- diffraction around the sides of the building with the largest correction
        if do_sides:
            tr_s = 10 ** (-att / 10); tr_u = np.maximum(tr_s, 10 ** (-CAP / 10))          # energy transmission over the top (uncapped; capped)
            if len(q):
                o = np.lexsort((val, q)); qs = q[o]; lastm = np.r_[qs[1:] != qs[:-1], True]; pq = qs[lastm]; pb = bj[o][lastm]; pv = val[o][lastm]
                m = (pv > 0) & (E0[ri[pq]] >= 10 ** (L0MIN / 10)); pq = pq[m]; pb = pb[m]
                Sxy = np.c_[sx[si[pq]], sy[si[pq]]]; Rxy = np.c_[rx[ri[pq]], ry[ri[pq]]]; V = HV[pb]; M = HM[pb]
                # lower bound of the detour on each side: best single vertex
                dS = np.hypot(V[:, :, 0] - Sxy[:, None, 0], V[:, :, 1] - Sxy[:, None, 1]); dR = np.hypot(V[:, :, 0] - Rxy[:, None, 0], V[:, :, 1] - Rxy[:, None, 1])
                dd = np.hypot(Rxy[:, 0] - Sxy[:, 0], Rxy[:, 1] - Sxy[:, 1]); det = dS + dR - dd[:, None]
                u = Rxy - Sxy; cr = u[:, None, 0] * (V[:, :, 1] - Sxy[:, None, 1]) - u[:, None, 1] * (V[:, :, 0] - Sxy[:, None, 0])
                lbL = np.where(M & (cr > EPS), det, -1.0).max(1); lbR = np.where(M & (cr < -EPS), det, -1.0).max(1)
                near = (np.minimum(np.maximum(lbL, 0), np.maximum(lbR, 0)) < SIDE_MAX)
                k = np.where(near)[0]; Sk = Sxy[k]; Rk = Rxy[k]; ex = np.zeros(len(k)); ok = np.ones(len(k), bool)
                for Pk in (Sk, Rk):      # a source or receiver in a recess of the building: start from the nearest point of the hull
                    n_ = np.where(inside_hull(Pk, V[k], M[k]))[0]
                    if len(n_):
                        Pn = to_hull(Pk[n_], V[k[n_]], M[k[n_]]); ok[n_] &= ~X.inner(Pk[n_, 0], Pk[n_, 1], Pn[:, 0], Pn[:, 1], pb[k[n_]])
                        ex[n_] += np.hypot(Pn[:, 0] - Pk[n_, 0], Pn[:, 1] - Pk[n_, 1]); Pk[n_] = Pn
                S_['side_skipped_inside'] += int((~ok).sum()); k = k[ok]; Sk = Sk[ok]; Rk = Rk[ok]; ex = ex[ok]; S_['side_exact'] += len(k)
                if len(k):
                    Vk = V[k]; Mk = M[k]; pk = pq[k]; bk = pb[k]
                    hs = hsr[pk]; hr = HR[pk]; dz2 = (hr - hs) ** 2; d3 = np.sqrt(dd[k] ** 2 + dz2)
                    add_s = np.zeros(len(k)); add_u = np.zeros(len(k))
                    for sign in (1, -1):
                        L, f, la = side_path(Sk, Rk, Vk, Mk, sign); Lt = L + ex
                        trs = 10 ** (-dif(np.maximum(np.sqrt(Lt * Lt + dz2) - d3, 0.0)) / 10); add_u += trs
                        # free segments S -> first vertex and last vertex -> R: blocked by another building higher than the path there;
                        # paths that add less than SMALL of the receiver's energy are left out without a test
                        blocked = e[pk] * trs < SMALL * E1[ri[pk]]
                        for (x0, y0, x1, y1, s0) in ((Sk[:, 0], Sk[:, 1], f[:, 0], f[:, 1], np.zeros(len(k))),
                                                     (la[:, 0], la[:, 1], Rk[:, 0], Rk[:, 1], L - np.hypot(Rk[:, 0] - la[:, 0], Rk[:, 1] - la[:, 1]))):
                            o_ = np.where(~blocked)[0]
                            if len(o_) == 0: break
                            qq, bb = X.seg(x0[o_], y0[o_], x1[o_], y1[o_]); qq = o_[qq]; mm = bb != bk[qq]; qq, bb = qq[mm], bb[mm]
                            if len(qq):
                                sl = np.maximum(np.hypot(x1[qq] - x0[qq], y1[qq] - y0[qq]), 1e-9)
                                t = np.clip(((cx[bb] - x0[qq]) * (x1[qq] - x0[qq]) + (cy[bb] - y0[qq]) * (y1[qq] - y0[qq])) / sl ** 2, 0, 1)
                                z = hs[qq] + (hr[qq] - hs[qq]) * (s0[qq] + t * sl) / np.maximum(L[qq], 1e-9)
                                blocked[qq[hb[bb] > z]] = True
                        add_s += np.where(blocked, 0.0, trs)
                    tr_s[pk] += add_s; tr_u[pk] += add_u
            np.add.at(ES, ri, e * np.maximum(np.minimum(tr_s, 1.0), 10 ** (-CAP / 10)) ** (att > 0)); np.add.at(ESU, ri, e * np.minimum(tr_u, 1.0) ** (att > 0))
        # ---- first-order reflections
        if do_refl and len(wax):
            L0c = 10 * np.log10(np.maximum(E0[i0:i1], 1e-30)); rsel = np.where(L0c >= L0MIN)[0]
            if len(rsel):
                S_['refl_receivers'] += len(rsel); start = np.cumsum(ln) - ln
                cand = wt.query_ball_point(np.c_[rx[i0 + rsel], ry[i0 + rsel]], RW + 5.0); cl = np.array([len(x) for x in cand])
                if cl.sum():
                    pr = np.repeat(rsel, cl); pw = np.concatenate([np.asarray(x, dtype=int) for x in cand if len(x)])
                    Px = rx[i0 + pr]; Py = ry[i0 + pr]; sP = (Px - wax[pw]) * wnx[pw] + (Py - way[pw]) * wny[pw]
                    # distance to the piece itself (not to its line) within RW, receiver in front of the wall
                    tt = np.clip(((Px - wax[pw]) * wex[pw] + (Py - way[pw]) * wey[pw]) / wl[pw] ** 2, 0, 1)
                    dw = np.hypot(Px - wax[pw] - tt * wex[pw], Py - way[pw] - tt * wey[pw]); m = (sP >= dmin) & (dw <= RW); pr, pw, sP = pr[m], pw[m], sP[m]
                    if len(pr):   # wall midpoint visible from the receiver (no building higher than the receiver in between, the reflecting building excepted)
                        Px = rx[i0 + pr]; Py = ry[i0 + pr]; mxo = wmx[pw] + 0.05 * wnx[pw]; myo = wmy[pw] + 0.05 * wny[pw]
                        qq, bb = X.seg_refl(Px, Py, mxo, myo, wb[pw]); mm = hb[bb] > hrec; hid = np.zeros(len(pr), bool); hid[qq[mm]] = True
                        pr, pw, sP = pr[~hid], pw[~hid], sP[~hid]; S_['refl_walls'] += len(pr)
                    # triples (receiver, wall piece, source) in batches
                    cnt = ln[pr]; cum = np.cumsum(cnt); b0 = 0
                    while b0 < len(pr):
                        b1 = int(np.searchsorted(cum, (cum[b0 - 1] if b0 else 0) + 3_000_000, side='right')); b1 = max(b1, b0 + 1)
                        c = cnt[b0:b1]; tot = int(c.sum())
                        if tot:
                            tp = np.repeat(np.arange(b0, b1), c); off = np.arange(tot) - np.repeat(np.cumsum(c) - c, c)
                            w = pw[tp]; rloc = pr[tp]; sidx = si[start[rloc] + off]; s_p = sP[tp]
                            Sx = sx[sidx]; Sy = sy[sidx]; sS = (Sx - wax[w]) * wnx[w] + (Sy - way[w]) * wny[w]
                            Pmx = rx[i0 + rloc] - 2 * s_p * wnx[w]; Pmy = ry[i0 + rloc] - 2 * s_p * wny[w]     # mirror image of the receiver
                            ok = sS > 0.05; t = np.where(ok, sS / (sS + s_p), 0.0); Qx = Sx + t * (Pmx - Sx); Qy = Sy + t * (Pmy - Sy)
                            tau = ((Qx - wax[w]) * wex[w] + (Qy - way[w]) * wey[w]) / wl[w] ** 2; dm = np.hypot(Pmx - Sx, Pmy - Sy)
                            hs = sh[sidx]; zq = hs + (hrec - hs) * t
                            ok &= (tau >= 0) & (tau <= 1) & (dm <= CUT) & (zq <= hb[wb[w]]); v = np.where(ok)[0]
                            if len(v):
                                w = w[v]; rg = i0 + rloc[v]; sidx = sidx[v]; dm = np.maximum(dm[v], 1.0); hs = hs[v]
                                Qx = Qx[v] + 0.05 * wnx[w]; Qy = Qy[v] + 0.05 * wny[w]; Sx = Sx[v]; Sy = Sy[v]; l1 = np.hypot(Qx - Sx, Qy - Sy)
                                attr = np.zeros(len(v))
                                for (x0, y0, x1, y1, s0) in ((Sx, Sy, Qx, Qy, np.zeros(len(v))), (Qx, Qy, rx[rg], ry[rg], l1)):
                                    qq, bb = X.seg_refl(x0, y0, x1, y1, wb[w])
                                    if len(qq):
                                        sl = np.maximum(np.hypot(x1[qq] - x0[qq], y1[qq] - y0[qq]), 1e-9)
                                        aa = s0[qq] + np.clip(((cx[bb] - x0[qq]) * (x1[qq] - x0[qq]) + (cy[bb] - y0[qq]) * (y1[qq] - y0[qq])) / sl, 0, sl)
                                        aa = np.clip(aa, 1.0, np.maximum(dm[qq] - 0.5, 1.0)); h = hb[bb]; hq = hs[qq]
                                        delta = np.hypot(aa, h - hq) + np.hypot(dm[qq] - aa, h - hrec) - np.hypot(dm[qq], hrec - hq)
                                        delta = np.where(h > hq + (hrec - hq) * aa / dm[qq], delta, -1.0); np.maximum.at(attr, qq, dif(delta))
                                er = RHO * sw[sidx] / (dm * dm + (hrec - hs) ** 2) * 10 ** (-np.minimum(attr, CAP) / 10); np.add.at(ER, rg, er); S_['refl_paths'] += len(v)
                        b0 = b1
        if (i0 // chunk) % 25 == 0: log(i0, nr, 'rays', nray, round(time.time() - t0), 's')
    floor = 40 if pts is None else 0
    Lv = lambda E: np.clip(10 * np.log10(np.maximum(E, 1e-30)), floor, None).astype('float32')
    out = {'gid': gid[rb] if pts is None else np.arange(nr), 'len': rl, 'L0': Lv(E0), 'Lu': Lv(EU)}
    for c in CAPS: out[f'Lc{c}'] = Lv(E1 if c == CAP else EC[c])
    if do_sides: out['Ls'] = Lv(ES); out['Lsu'] = Lv(ESU)
    if do_refl:
        out['Lr'] = Lv(E1 + ER); out['Lx'] = Lv(ER)
        if do_sides: out['Lsr'] = Lv(ES + ER)
    if stats is not None: stats.update(S_)
    log('done', round(time.time() - t0), 's rays', nray, S_)
    return pd.DataFrame(out)
