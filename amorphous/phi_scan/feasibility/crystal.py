#!/usr/bin/env python
"""Crystallisation check of the phi = 0.30 frozen liquid: 10k MC sweeps (yk_phi0.30_repel.gsd) vs a further 90k sweeps
(long_phi0.30_repel.gsd). Neighbours: centre distance below the first minimum of g(r). Ten Wolde criterion: normalised
q6 vectors, bond crystalline if Re(q6_i . q6_j*) > 0.7, sphere crystal-like if >= 8 such bonds; Lechner-Dellago averaged
q4bar, q6bar (fcc 0.19/0.57, bcc 0.04/0.45 for reference; liquid ~0.03/0.15). Also S_V peak. Writes crystal.json."""
import json, sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from scipy.special import sph_harm_y
H = Path(__file__).parent; W = H.parents[2]
sys.path.insert(0, str(W / 'tools')); sys.path.insert(0, str(H.parent))
import hemmann_compare as HC; from shell_metrics import r_first_min
from structure_summary import sv, summary
def qlm(p, L, nb, l):
    out = np.zeros((len(p), 2 * l + 1), complex)
    for i, js in enumerate(nb):
        v = p[js] - p[i]; v -= L * np.round(v / L); rr = np.linalg.norm(v, axis=1)
        th = np.arccos(np.clip(v[:, 2] / rr, -1, 1)); ph = np.arctan2(v[:, 1], v[:, 0])
        out[i] = [sph_harm_y(l, m, th, ph).mean() for m in range(-l, l + 1)]
    return out
res = {}
for lab, fn in (('10k sweeps', H.parent / 'yk_phi0.30_repel.gsd'), ('100k sweeps', H / 'long_phi0.30_repel.gsd')):
    p, r, L = HC.load_spheres(fn); rmin, _ = r_first_min(p, L, 2 * r.mean())
    t = cKDTree(p, boxsize=L); nb = [np.array([j for j in js if j != i]) for i, js in enumerate(t.query_ball_point(p, rmin))]
    q6 = qlm(p, L, nb, 6); q4 = qlm(p, L, nb, 4)
    u = q6 / np.linalg.norm(q6, axis=1)[:, None]
    nconn = np.array([(np.real((u[js] * np.conj(u[i])).sum(1)) > 0.7).sum() for i, js in enumerate(nb)])
    avg = lambda q: np.array([np.sqrt(4 * np.pi / q.shape[1] * (np.abs(q[np.r_[i, js]].mean(0)) ** 2).sum()) for i, js in enumerate(nb)])
    q6b, q4b = avg(q6), avg(q4)
    kd, S, phi, dm = sv(str(fn)); s = summary(kd, S, phi, dm, (700,), 1.157)
    res[lab] = dict(frac_crystal_like=float((nconn >= 8).mean()), mean_connections=float(nconn.mean()), q6bar=float(q6b.mean()),
                    q4bar=float(q4b.mean()), q6bar_p99=float(np.quantile(q6b, 0.99)), SV_peak=float(s['peak']), SV_fwhm=float(s['width']),
                    SV_red=float(s['q'][700]))
    print(lab, {k: round(v, 4) for k, v in res[lab].items()}, flush=True)
json.dump(res, open(H / 'crystal.json', 'w'), indent=1)
