#!/usr/bin/env python
"""Drying-shrinkage test: the phi = 0.30 film slab (slab_0.30.gsd, hue-matched sizes) compressed (a) along z only (film
clamped laterally by the substrate) and (b) isotropically, by 5, 10, 15 % (linear). Sphere sizes are kept; overlaps
created by the compression are removed by FIRE (radii + 0.5 nm). Writes slab_z<c>.gsd, slab_iso<c>.gsd, compress.json."""
import json, sys
from pathlib import Path
import numpy as np, gsd.hoomd
H = Path(__file__).parent; W = H.parents[2]
sys.path.insert(0, str(W / 'tools')); import make_mrj as M
f = gsd.hoomd.open(str(H.parent / 'slab_0.30.gsd'))[-1]
L0 = np.asarray(f.configuration.box[:3], float); p0 = np.asarray(f.particles.position, float); r = np.asarray(f.particles.diameter, float) / 2
def film(p): return (p[:, 2] + r).max() - (p[:, 2] - r).min()
def phi(p, L):
    return (4 / 3 * np.pi * r ** 3).sum() / (L[0] * L[1] * film(p))
res = {'ref': dict(phi_film=phi(p0, L0), film_nm=film(p0))}
for mode in ('z', 'iso'):
    for c in (5, 10, 15):
        s = 1 - c / 100; sc = np.array([1, 1, s]) if mode == 'z' else np.array([s, s, s])
        L = L0 * np.array([sc[0], sc[1], 1.0]); zc = p0[:, 2].mean()
        p = p0.copy(); p[:, :2] *= sc[:2]; p[:, 2] = zc + (p0[:, 2] - zc) * sc[2]
        x = (p + L / 2) % L
        dd0 = None
        x2, U, nc, it = M.fire(x.copy(), r + 0.5, L, r.max() + 0.5, maxit=50000); x2 %= L
        dd = x2 - x; dd -= L * np.round(dd / L)
        q = x2 - L / 2
        g = gsd.hoomd.Frame(); g.configuration.box = [*L, 0, 0, 0]; g.particles.types = f.particles.types
        for a in ('typeid', 'charge', 'mass', 'diameter'): setattr(g.particles, a, np.asarray(getattr(f.particles, a)))
        g.particles.position = q.astype(np.float32); g.particles.N = len(q)
        with gsd.hoomd.open(str(H / f'slab_{mode}{c}.gsd'), 'w') as o: o.append(g)
        res[f'{mode}{c}'] = dict(phi_film=phi(q, L), film_nm=film(q), box_xy_nm=L[0], fire_iter=int(it), max_disp_nm=float(np.linalg.norm(dd, axis=1).max()),
                                 rms_disp_nm=float(np.sqrt((dd ** 2).sum(1).mean())))
        print(mode, c, {k: round(v, 3) for k, v in res[f'{mode}{c}'].items()}, flush=True)
print('ref', res['ref'])
json.dump(res, open(H / 'compress.json', 'w'), indent=1)
