#!/usr/bin/env python
"""Hemmann et al. (Adv. Funct. Mater. 2026, arXiv:2601.10333) order metrics for the solid and the void network of the
five Fig. 3 structures and the A. graafi tomogram, all on blocks of the tomogram's size (non-periodic, same estimator).

Networks
  solid: vertices = sphere centres (PS only), bonds = pairs with surface gap < GAP (default 20 nm, about 0.1 d).
         The tomogram uses its watershed sphere table (3Dparticle_analysis.csv; columns X, Z, Y map to the mask axes
         x, y, z, scaled by 15/18 to the vox15 frame, + half a voxel; interior IoU with the mask 0.73).
  void:  pore network of the voxelised void (15 nm voxels, as the tomogram): distance map of the void, peaks = pore
         centres (SNOW-type: smoothed distance map, local maxima, a peak is dropped if a higher peak lies inside its
         maximal ball), priority-flood watershed of the void into pores, bonds = pores sharing >= 3 voxel faces.
         Same procedure on the tomogram's segmented mask.
  Lengths in units of d = mean bond length of the network itself.

Metrics (Hemmann et al., Sec. Order metrics; definitions as in network_metrics.py), evaluated on interior vertices
(> 1 d from every block face) so that the cut block faces do not bias them:
  Z mean/std; sigma_r (bond-length s.d./d); sigma_theta (bond-angle s.d.); q_l mean/std for l = 0..12 (Steinhardt, bond neighbours);
  h_phi (dihedral entropy, 18 bins); h_b (bond-orientation entropy, 40 bins); r_nn, r_u (cumulative coordination
  reaches 1 for bonded / non-bonded pairs); delta_c (rms of the Gelb pore radius around the thin-bond network, grid
  0.2 d); rings (shortest ring per bond, size <= 10): mean/std size and mean/std ring radius r_s.
  Hyperuniformity exponents and anisotropy (reciprocal space) need periodic boxes and are not computed for blocks.
For the simulated structures, NBLK blocks are cut at random offsets from the periodic box (wrap-around), mean +- s.d.

  python hemmann_compare.py [--gap 20] [--nblk 4] [--out ../amorphous/network/hemmann_compare]
"""
import argparse
import heapq
import json
import math
from collections import deque
from pathlib import Path

import gsd.hoomd
import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from scipy.special import sph_harm_y
from numba import njit

W = Path(__file__).resolve().parents[1]
VOX = 15.0
MIN_THROAT = 3      # shared voxel faces (15 nm)^2 for a pore-pore bond; single-voxel contacts are segmentation noise
TOMO = W / 'amorphous/beetle/agraafi_tomo_voxels.npz'
TOMO_SPH = W / 'amorphous/beetle/agraafi_tomo_spheres_vox15.npz'   # from 3Dparticle_analysis.csv, see its note
SIMS = [('MRJ', 'mrj/mrj_4x4x3.gsd'), ('stealthy', 'mrj/stealthy_chi0.40.gsd'),
        ('UV lock (dried)', 'uv_lock/scr/base50g12/dry.gsd'), ('PACS lock', 'charged_lock/B/final_frame.gsd'),
        ('ideal lock', 'mrj/yukawa_d30_repel.gsd')]


# ---------------- inputs ----------------
def load_spheres(fn):
    f = gsd.hoomd.open(str(fn))[-1]
    L = np.asarray(f.configuration.box[:3], float)
    keep = np.array([not f.particles.types[t].startswith('P') for t in f.particles.typeid])
    p = np.asarray(f.particles.position, float)[keep]
    r = np.asarray(f.particles.diameter, float)[keep] / 2
    return (p + L / 2) % L, r, L


def cut_block(p, r, L, size, off):
    """spheres (with periodic images) overlapping the block [off, off+size); returns block coordinates"""
    out_p, out_r = [], []
    sh = np.stack(np.meshgrid(*[[-1, 0, 1]] * 3, indexing='ij'), -1).reshape(-1, 3) * L
    for s in sh:
        q = p + s - off
        m = np.all((q > -r[:, None]) & (q < size + r[:, None]), axis=1)
        out_p.append(q[m]); out_r.append(r[m])
    return np.vstack(out_p), np.concatenate(out_r)


def voxelise(p, r, shape):
    m = np.zeros(shape, bool)
    for c, rr in zip(p / VOX - 0.5, r / VOX):
        lo = np.maximum(np.floor(c - rr).astype(int), 0)
        hi = np.minimum(np.ceil(c + rr).astype(int) + 1, shape)
        if np.any(hi <= lo):
            continue
        g = np.ogrid[lo[0]:hi[0], lo[1]:hi[1], lo[2]:hi[2]]
        m[lo[0]:hi[0], lo[1]:hi[1], lo[2]:hi[2]] |= ((g[0] - c[0]) ** 2 + (g[1] - c[1]) ** 2 + (g[2] - c[2]) ** 2) <= rr ** 2
    return m


# ---------------- networks ----------------
def sphere_network(p, r, gap):
    t = cKDTree(p)
    pr = t.query_pairs(2 * r.max() + gap, output_type='ndarray')
    g = np.linalg.norm(p[pr[:, 1]] - p[pr[:, 0]], axis=1) - r[pr].sum(1)
    return p, pr[g < gap]


def pore_network(void):
    """SNOW-type pore network of a boolean void mask (voxel units -> nm)."""
    dt = ndi.distance_transform_edt(void)
    dts = ndi.gaussian_filter(dt, 0.4) * void
    peak = (dts == ndi.maximum_filter(dts, footprint=ball(2))) & (dt >= 2)
    lab, n = ndi.label(peak, structure=np.ones((3, 3, 3)))
    cen = np.array(ndi.maximum_position(dts, lab, range(1, n + 1)), float)       # one voxel per plateau
    h = dt[tuple(cen.astype(int).T)]
    # trim: drop a peak if a higher one lies within its maximal ball (saddle / ridge peaks)
    o = np.argsort(-h)
    cen, h = cen[o], h[o]
    t = cKDTree(cen)
    keep = np.ones(len(cen), bool)
    for i in range(len(cen)):
        if not keep[i]:
            continue
        for j in t.query_ball_point(cen[i], h[i]):
            if j > i:
                keep[j] = False
    cen, h = cen[keep], h[keep]
    mk = np.zeros(void.shape, np.int32)
    mk[tuple(cen.astype(int).T)] = np.arange(1, len(cen) + 1)
    ws = flood(-dts, mk, void)
    pairs = []
    for ax in range(3):
        a = np.moveaxis(ws, ax, 0)
        u, v = a[:-1].ravel(), a[1:].ravel()
        m = (u > 0) & (v > 0) & (u != v)
        pairs.append(np.sort(np.stack([u[m], v[m]], 1), 1))
    pairs, cnt = np.unique(np.vstack(pairs), axis=0, return_counts=True)
    pairs = pairs[cnt >= MIN_THROAT] - 1
    return (cen + 0.5) * VOX, pairs, h * VOX


@njit(cache=True)
def _flood(cost, lab, void):
    """Meyer priority-flood watershed on a 3D grid (6-neighbours); ties broken first-in first-out."""
    nx, ny, nz = cost.shape
    h = [(0.0, np.int64(0), np.int64(0), np.int64(0), np.int64(0))]
    h.pop()
    cnt = np.int64(0)
    off = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], np.int64)
    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                if lab[i, j, k] > 0:
                    heapq.heappush(h, (cost[i, j, k], cnt, np.int64(i), np.int64(j), np.int64(k))); cnt += 1
    while len(h) > 0:
        c, _, i, j, k = heapq.heappop(h)
        L = lab[i, j, k]
        for q in range(6):
            a, b, e = i + off[q, 0], j + off[q, 1], k + off[q, 2]
            if a < 0 or b < 0 or e < 0 or a >= nx or b >= ny or e >= nz:
                continue
            if void[a, b, e] and lab[a, b, e] == 0:
                lab[a, b, e] = L
                heapq.heappush(h, (max(cost[a, b, e], c), cnt, a, b, e)); cnt += 1
    return lab


def flood(cost, markers, void):
    return _flood(cost.astype(np.float64), markers.astype(np.int32).copy(), void)


def ball(rad):
    g = np.ogrid[-rad:rad + 1, -rad:rad + 1, -rad:rad + 1]
    return (g[0] ** 2 + g[1] ** 2 + g[2] ** 2) <= rad ** 2


# ---------------- metrics (non-periodic, interior vertices) ----------------
def metrics(p, bonds, size):
    n = len(p)
    v = p[bonds[:, 1]] - p[bonds[:, 0]]
    d = np.linalg.norm(v, axis=1).mean()
    inner = np.all((p > d) & (p < size - d), axis=1)
    nb = [[] for _ in range(n)]
    for i, j in bonds:
        nb[i].append(j); nb[j].append(i)
    Z = np.array([len(nb[i]) for i in range(n)])
    ii = np.flatnonzero(inner)
    bi = inner[bonds[:, 0]] | inner[bonds[:, 1]]
    blen = np.linalg.norm(v[bi], axis=1) / d
    ang, q = [], {l: [] for l in range(13)}
    for i in ii:
        if len(nb[i]) < 2:
            continue
        u = p[nb[i]] - p[i]; rr = np.linalg.norm(u, axis=1); u = u / rr[:, None]
        c = u @ u.T; iu = np.triu_indices(len(u), 1)
        ang.append(np.degrees(np.arccos(np.clip(c[iu], -1, 1))))
        th, ph = np.arccos(np.clip(u[:, 2], -1, 1)), np.arctan2(u[:, 1], u[:, 0])
        for l in range(13):   # all l = 0..12, as in Hemmann et al. (q_0 = 1 by construction)
            qlm = np.array([sph_harm_y(l, m, th, ph).mean() for m in range(-l, l + 1)])
            q[l].append(np.sqrt(4 * np.pi / (2 * l + 1) * np.sum(np.abs(qlm) ** 2)))
    ang = np.concatenate(ang)
    dih = []
    for a, b in bonds[inner[bonds[:, 0]] & inner[bonds[:, 1]]]:
        rab = p[b] - p[a]
        for j in nb[a]:
            if j == b:
                continue
            for k in nb[b]:
                if k in (a, j):
                    continue
                n1, n2 = np.cross(p[a] - p[j], rab), np.cross(rab, p[k] - p[b])
                dih.append(math.atan2(np.dot(rab, np.cross(n1, n2)), np.linalg.norm(rab) * np.dot(n1, n2)))
    hh = np.histogram(np.degrees(dih), bins=18, range=(-180, 180))[0]; pp = hh[hh > 0] / hh.sum()
    h_phi = -np.sum(pp * np.log(pp)) / np.log(18)
    B = icosa_bins(); vb = v[bi] / np.linalg.norm(v[bi], axis=1)[:, None]
    pp = np.bincount(np.argmax(np.abs(vb @ B.T), 1), minlength=len(B)) / len(vb); pp = pp[pp > 0]
    h_b = -np.sum(pp * np.log(pp)) / np.log(len(B))
    rn, ru = rnn_ru(p, bonds, d, inner)
    dc = delta_c(p, bonds, d, size)
    rs = rings(p, nb, bonds[inner[bonds[:, 0]] & inner[bonds[:, 1]]], d)
    return dict(N_inner=int(inner.sum()), d_nm=d, Z=Z[inner].mean(), Z_sd=Z[inner].std(), sigma_r=blen.std(),
                sigma_theta=ang.std(), q4=np.mean(q[4]), q6=np.mean(q[6]), q4_sd=np.std(q[4]), q6_sd=np.std(q[6]),
                ql=[float(np.mean(q[l])) for l in range(13)], ql_sd=[float(np.std(q[l])) for l in range(13)], h_phi=h_phi, h_b=h_b,
                r_nn=rn, r_u=ru, delta_c=dc, ring_s=rs[0], ring_s_sd=rs[1], ring_r=rs[2], ring_r_sd=rs[4], frac_in_rings=rs[3])


def icosa_bins():
    ph = (1 + 5 ** 0.5) / 2
    V = np.array([[-1, ph, 0], [1, ph, 0], [-1, -ph, 0], [1, -ph, 0], [0, -1, ph], [0, 1, ph], [0, -1, -ph], [0, 1, -ph],
                  [ph, 0, -1], [ph, 0, 1], [-ph, 0, -1], [-ph, 0, 1]], float)
    V /= np.linalg.norm(V, axis=1)[:, None]
    F = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6),
         (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9), (4, 9, 5), (2, 4, 11), (6, 2, 10), (8, 6, 7),
         (9, 8, 1)]
    P = []
    for a, b, c in F:                                   # once-subdivided icosahedron: 80 faces -> 40 hemisphere bins
        A, Bq, C = V[a], V[b], V[c]
        ab, bc, ca = [(x + y) / np.linalg.norm(x + y) for x, y in ((A, Bq), (Bq, C), (C, A))]
        for t in ((A, ab, ca), (ab, Bq, bc), (ca, bc, C), (ab, bc, ca)):
            m = sum(t); P.append(m / np.linalg.norm(m))
    P = np.array(P)
    P = P[(P[:, 2] > 1e-9) | ((np.abs(P[:, 2]) < 1e-9) & (P[:, 1] > 0))]
    return P


def rnn_ru(p, bonds, d, inner):
    t = cKDTree(p)
    pr = t.query_pairs(2.5 * d, output_type='ndarray')
    pr = pr[inner[pr[:, 0]] | inner[pr[:, 1]]]
    dist = np.linalg.norm(p[pr[:, 1]] - p[pr[:, 0]], axis=1) / d
    w = inner[pr[:, 0]].astype(int) + inner[pr[:, 1]].astype(int)          # ends that are interior vertices
    bset = set(map(tuple, np.sort(bonds, 1)))
    isb = np.array([(a, b) in bset for a, b in np.sort(pr, 1)])
    out = []
    for m in (isb, ~isb):
        o = np.argsort(dist[m]); Zc = np.cumsum(w[m][o]) / inner.sum()
        out.append(dist[m][o][np.searchsorted(Zc, 1.0)] if Zc[-1] >= 1 else np.nan)
    return out


def delta_c(p, bonds, d, size, h=0.2):
    """rms Gelb pore radius of the space around the thin-bond network, interior region only (units of d)"""
    a = p[bonds[:, 0]] / d; b = (p[bonds[:, 1]] - p[bonds[:, 0]]) / d
    mid = a + b / 2; S = size / d
    n = np.maximum(np.round(S / h).astype(int), 4)
    ax = [(np.arange(m) + 0.5) * S[q] / m for q, m in enumerate(n)]
    g = np.stack(np.meshgrid(*ax, indexing='ij'), -1).reshape(-1, 3)
    t = cKDTree(mid); _, idx = t.query(g, k=min(24, len(mid)))
    A, Bv = a[idx], b[idx]
    tt = np.clip(((g[:, None] - A) * Bv).sum(-1) / (Bv ** 2).sum(-1), 0, 1)
    R = np.linalg.norm(g[:, None] - (A + tt[..., None] * Bv), axis=-1).min(1).reshape(n)
    # Gelb: each point gets the radius of the largest empty ball (centred on the grid) that covers it
    out = np.zeros_like(R)
    for rad in np.unique(np.round(R[R > 0] / h) * h)[::-1]:
        cen = np.abs(R - rad) < h / 2
        if not cen.any():
            continue
        k = int(math.ceil(rad / h))
        cov = ndi.binary_dilation(cen, structure=ball(k)) if k > 0 else cen
        out[(out == 0) & cov] = rad
    inner = np.all((g > 1) & (g < S - 1), axis=1).reshape(n)
    return math.sqrt(np.mean(out[inner] ** 2))


def rings(p, nb, bonds, d, smax=10, sample=2000, seed=0):
    rng = np.random.default_rng(seed)
    sel = bonds if len(bonds) <= sample else bonds[rng.choice(len(bonds), sample, replace=False)]
    sizes, radii, hit = [], [], 0
    from matplotlib.path import Path as MPath
    for a, b in sel:
        prev = {a: -1}; dep = {a: 0}; qq = deque([a]); done = False
        while qq and not done:
            x = qq.popleft()
            if dep[x] >= smax - 1:
                continue
            for z in nb[x]:
                if (x == a and z == b) or z in prev:
                    continue
                prev[z] = x; dep[z] = dep[x] + 1
                if z == b:
                    done = True; break
                qq.append(z)
        if not done:
            continue
        hit += 1
        path = [b]
        while path[-1] != a:
            path.append(prev[path[-1]])
        P = p[path] / d
        nrm = np.zeros(3)
        for i in range(len(P)):
            a_, b_ = P[i], P[(i + 1) % len(P)]
            nrm += [(a_[1] - b_[1]) * (a_[2] + b_[2]), (a_[2] - b_[2]) * (a_[0] + b_[0]), (a_[0] - b_[0]) * (a_[1] + b_[1])]
        nrm /= np.linalg.norm(nrm)
        e1 = np.cross(nrm, [1, 0, 0] if abs(nrm[0]) < 0.9 else [0, 1, 0]); e1 /= np.linalg.norm(e1); e2 = np.cross(nrm, e1)
        Q = np.column_stack([P @ e1, P @ e2]); lo, hi = Q.min(0), Q.max(0)
        gx = np.stack(np.meshgrid(np.linspace(lo[0], hi[0], 40), np.linspace(lo[1], hi[1], 40)), -1).reshape(-1, 2)
        ins = MPath(Q).contains_points(gx)
        if not ins.any():
            continue
        G = gx[ins]; A_, AB = Q, np.roll(Q, -1, 0) - Q
        t_ = np.clip(((G[:, None] - A_[None]) * AB[None]).sum(-1) / (AB ** 2).sum(-1)[None], 0, 1)
        radii.append(np.linalg.norm(G[:, None] - (A_[None] + t_[..., None] * AB[None]), axis=-1).min(1).max())
        sizes.append(len(path))
    return np.mean(sizes), np.std(sizes), np.mean(radii), hit / len(sel), np.std(radii)


# ---------------- driver ----------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--gap', type=float, default=20.0, help='surface gap (nm) below which two spheres are bonded')
    ap.add_argument('--nblk', type=int, default=4, help='blocks per simulated structure')
    ap.add_argument('--out', default=str(W / 'amorphous/network/hemmann_compare'))
    ap.add_argument('--sims', default=None, help='JSON list of [name, path relative to work/] replacing the default SIMS')
    a = ap.parse_args()
    sims = json.loads(a.sims) if a.sims else SIMS
    tm = np.load(TOMO); mask = tm['mask']
    # crop the empty margins of the tomogram (slab profile of phi below 0.45)
    lo, hi = [], []
    for ax in range(3):
        pr = ndi.uniform_filter1d(mask.mean(tuple(i for i in range(3) if i != ax)), 5)
        ok = np.flatnonzero(pr > 0.45); lo.append(ok[0]); hi.append(ok[-1] + 1)
    mask = mask[lo[0]:hi[0], lo[1]:hi[1], lo[2]:hi[2]]
    shape = np.array(mask.shape); size = shape * VOX
    print('tomogram block', shape, 'voxels =', size / 1000, 'um, phi', round(mask.mean(), 3))
    res = {}

    def run(name, solid_p, solid_r, solid_mask, tag):
        ps, bs = sphere_network(solid_p, solid_r, a.gap)
        pv, bv, hv = pore_network(~solid_mask)
        ms, mv = metrics(ps, bs, size), metrics(pv, bv, size)
        inner = np.all((pv > mv['d_nm']) & (pv < size - mv['d_nm']), 1)
        mv['pore_radius_nm'] = float(hv[inner].mean())
        ms['phi_voxel'] = mv['phi_voxel'] = float(solid_mask.mean())
        res.setdefault(name, []).append(dict(solid=ms, void=mv))
        print(f"{name:16s} {tag}: phi {solid_mask.mean():.3f} | solid d {ms['d_nm']:.0f} nm Z {ms['Z']:.2f} q6 {ms['q6']:.3f} "
              f"s_th {ms['sigma_theta']:.1f} | void d {mv['d_nm']:.0f} nm Z {mv['Z']:.2f} q6 {mv['q6']:.3f} "
              f"s_r {mv['sigma_r']:.3f} s_th {mv['sigma_theta']:.1f} rp {mv['pore_radius_nm']:.0f} nm", flush=True)

    # tomogram: fitted spheres for the solid network, segmented mask for the void network
    b = np.load(TOMO_SPH)
    pt = b['position_nm'] - np.array(lo) * VOX
    run('A. graafi', pt, b['diameter_nm'] / 2, mask, 'tomogram')
    # control: void network of the tomogram mask smoothed by one voxel (removes segmentation roughness)
    sm = {}
    for lab, mm in (('raw', mask), ('smooth1', ndi.gaussian_filter(mask.astype(float), 1.0) > 0.5)):
        c, pr_, hv = pore_network(~mm); r_ = metrics(c, pr_, size)
        inn = np.all((c > r_['d_nm']) & (c < size - r_['d_nm']), 1)
        r_['pore_radius_nm'] = float(hv[inn].mean()); r_['phi'] = float(mm.mean()); sm[lab] = r_
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    json.dump(sm, open(str(Path(a.out).parent / 'beetle_void_smoothing.json'), 'w'), indent=1, default=float)
    print('tomogram void, smoothed mask: Z %.2f q6 %.3f delta_c %.3f' % (sm['smooth1']['Z'], sm['smooth1']['q6'], sm['smooth1']['delta_c']))
    rng = np.random.default_rng(1)
    for name, fn in sims:
        p, r, L = load_spheres(W / fn)
        for k in range(a.nblk):
            off = rng.uniform(0, L)
            bp, br = cut_block(p, r, L, size, off)
            run(name, bp, br, voxelise(bp, br, tuple(shape)), f'block {k}')
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    json.dump(res, open(a.out + '.json', 'w'), indent=1, default=float)
    print('wrote', a.out + '.json')


if __name__ == '__main__':
    main()
