#!/usr/bin/env python
"""Extra realisations (seeds 2-4) of the phi-scan structures: S_V summary and film slab, cut exactly as prepare.py
but with the seed-1 scale factor of the same phi (same sphere sizes, so only the realisation differs).
Writes summary_seeds.json and slab_<phi>_s<seed>.gsd."""
import json, sys
from pathlib import Path
import numpy as np, gsd.hoomd
H = Path(__file__).parent; W = H.parents[2]
sys.path.insert(0, str(W / 'tools')); from structure_summary import sv, summary
S1 = json.load(open(H.parent / 'summary.json'))
def mg(phi, ns=1.59):
    e = ns ** 2; return np.sqrt((e + 2 + 2 * phi * (e - 1)) / (e + 2 - phi * (e - 1)))
T = 2921.0; res = {}
for p in ('0.25', '0.30', '0.35', '0.385', '0.40'):
    for s in (2, 3, 4):
        f = H / f'yk_phi{p}_s{s}_repel.gsd'
        kd, Sv, phi, dm = sv(str(f)); ne = mg(phi); sm = summary(kd, Sv, phi, dm, (700,), ne)
        sc = S1[p]['scale']; fr = gsd.hoomd.open(str(f))[-1]
        L = np.asarray(fr.configuration.box[:3], float) * sc
        x = np.asarray(fr.particles.position, float) * sc; r = np.asarray(fr.particles.diameter, float) / 2 * sc
        x = (x + L / 2) % L - L / 2; win = T - 2 * r.max(); z0 = -L[2] / 2
        keep = (x[:, 2] >= z0) & (x[:, 2] < z0 + win); q = x[keep].copy(); q[:, 2] -= (q[:, 2] - r[keep]).min() + 2150.4
        g = gsd.hoomd.Frame(); g.configuration.box = [L[0], L[1], 4300.8, 0, 0, 0]; g.particles.types = fr.particles.types
        for a in ('typeid', 'charge', 'mass'): setattr(g.particles, a, np.asarray(getattr(fr.particles, a))[keep])
        g.particles.diameter = (2 * r[keep]).astype(np.float32); g.particles.position = q.astype(np.float32); g.particles.N = int(keep.sum())
        with gsd.hoomd.open(str(H / f'slab_{p}_s{s}.gsd'), 'w') as o: o.append(g)
        k = f'{p}_s{s}'
        res[k] = dict(phi=float(phi), peak=float(sm['peak']), kd_peak=float(sm['kpk']), fwhm=float(sm['width']), S_red700=float(sm['q'][700]),
                      lam_pk_d210=float(4 * np.pi * ne * dm / sm['kpk']), scale=sc, n_slab=int(keep.sum()),
                      film_nm=float((q[:, 2] + r[keep]).max() - (q[:, 2] - r[keep]).min()))
        print(f"{k}: peak {sm['peak']:.2f} at kd {sm['kpk']:.2f}, S_red {sm['q'][700]:.3f}, lam_pk {res[k]['lam_pk_d210']:.0f} nm "
              f"(seed 1: {S1[p]['peak']:.2f}, {S1[p]['lam_pk_d210']:.0f} nm), slab {keep.sum()}, {res[k]['film_nm']:.0f} nm")
json.dump(res, open(H / 'summary_seeds.json', 'w'), indent=1)
