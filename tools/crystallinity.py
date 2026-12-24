#!/usr/bin/env python
"""Fraction of crystal-like particles by the ten Wolde bond-order criterion (ten Wolde, Ruiz-Montero, Frenkel 1996).

For each particle i and its 12 nearest neighbours: q6m(i) = <Y6m(r_ij)>_j (Steinhardt). Two neighbours i, j share a
"solid-like bond" if the normalised dot product q6(i).q6(j)* / (|q6(i)||q6(j)|) > 0.7. A particle with >= 7 solid-like
bonds is crystal-like (fcc, hcp and bcc all qualify; a liquid or glass has almost none). Periodic boxes, minimum image.
Only large (type 'L*') particles are used when types are present. Also prints the Lechner-Dellago averaged q6.

    python crystallinity.py frame.gsd [more.gsd ...] [--nn 12 --dot 0.7 --nbonds 7]
"""
import argparse
import numpy as np
import gsd.hoomd
from scipy.spatial import cKDTree
from scipy.special import sph_harm_y


def crystal_like(p, L, nn=12, dot=0.7, nbonds=7):
    sh = (p + L / 2) % L
    _, j = cKDTree(sh, boxsize=L).query(sh, k=nn + 1); j = j[:, 1:]
    v = p[j] - p[:, None, :]; v -= L * np.round(v / L); r = np.linalg.norm(v, axis=2)
    th = np.arccos(np.clip(v[..., 2] / r, -1, 1)); ph = np.arctan2(v[..., 1], v[..., 0])
    qlm = np.stack([sph_harm_y(6, m, th, ph).mean(1) for m in range(-6, 7)], 1)           # (N, 13)
    qb = (qlm + qlm[j].sum(1)) / (nn + 1)                                                  # Lechner-Dellago average
    q6avg = np.sqrt(4 * np.pi / 13 * np.sum(np.abs(qb) ** 2, 1))
    qn = qlm / np.linalg.norm(qlm, axis=1)[:, None]
    d = np.real(np.einsum('nm,nkm->nk', qn, np.conj(qn[j])))
    return (d > dot).sum(1) >= nbonds, q6avg


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('gsd', nargs='+'); ap.add_argument('-f', '--frame', type=int, default=-1)
    ap.add_argument('--nn', type=int, default=12); ap.add_argument('--dot', type=float, default=0.7)
    ap.add_argument('--nbonds', type=int, default=7)
    a = ap.parse_args()
    for fn in a.gsd:
        f = gsd.hoomd.open(fn)[a.frame]; p = np.asarray(f.particles.position, float); L = np.asarray(f.configuration.box[:3], float)
        t = np.array(f.particles.types)[f.particles.typeid].astype(str)
        if np.char.startswith(t, 'L').any(): p = p[np.char.startswith(t, 'L')]
        xtal, q6 = crystal_like(p, L, a.nn, a.dot, a.nbonds)
        print(f'{fn}: N {len(p)}, crystal-like {100 * xtal.mean():.2f} %, averaged q6 {q6.mean():.3f}')
