#!/usr/bin/env python
"""Maximally random jammed (MRJ) packing of polydisperse spheres in a fully periodic box, written as GSD.

Protocol (O'Hern et al., PRE 68, 011306 (2003)): random positions at low phi, then a fast compression
by radius scaling; at each step the harmonic overlap energy U = sum (1 - d/(ri+rj))^2 is minimised
with FIRE. phi is increased until the minimum energy stays finite (jammed), then bisected between
the last unjammed and the first jammed packing (each trial starts from the last unjammed state).
The fast quench gives the MRJ state (phi_J ~ 0.64 for near-monodisperse spheres).

Radii: three sub-sizes r0*(1-a), r0, r0*(1+a) with weights 1/4, 1/2, 1/4 (as make_gas.py; CV = a/sqrt2).
Output radii are the jammed (touching) core radii scaled back to the nominal r0, so the box is scaled
accordingly. Types L98/L105/L112, charge -20 (PS), mass 1.

  python make_mrj.py mrj.gsd --box 4000 4000 4000 --r0 105 --poly 0.07
"""
import argparse
import time

import gsd.hoomd
import numpy as np
from scipy.spatial import cKDTree


def energy_forces(x, rad, L, rmax, tree_pairs=None):
    tree = cKDTree(x % L, boxsize=L)
    pr = tree.query_pairs(2 * rmax, output_type="ndarray")
    d = x[pr[:, 0]] - x[pr[:, 1]]
    d -= L * np.round(d / L)
    dist = np.linalg.norm(d, axis=1)
    s = rad[pr[:, 0]] + rad[pr[:, 1]]
    ov = dist < s
    pr, d, dist, s = pr[ov], d[ov], dist[ov], s[ov]
    delta = 1 - dist / s
    U = 0.5 * np.sum(delta ** 2)
    fmag = delta / s / dist  # -dU/d(dist) / dist
    fv = d * fmag[:, None]
    F = np.zeros_like(x)
    np.add.at(F, pr[:, 0], fv)
    np.add.at(F, pr[:, 1], -fv)
    return U, F, len(pr)


def fire(x, rad, L, rmax, ftol=1e-12, maxit=20000, dt0=None):
    """FIRE minimisation (Bitzek et al. PRL 97, 170201 (2006)); unit masses"""
    dt = dt0 or 0.05 * rad.min()
    dtmax = 10 * dt
    v = np.zeros_like(x)
    alpha, npos = 0.1, 0
    U, F, nc = energy_forces(x, rad, L, rmax)
    for it in range(maxit):
        P = np.sum(F * v)
        if P > 0:
            vn, fn = np.linalg.norm(v), np.linalg.norm(F)
            v = (1 - alpha) * v + alpha * F * vn / max(fn, 1e-300)
            npos += 1
            if npos > 5:
                dt = min(dt * 1.1, dtmax)
                alpha *= 0.99
        else:
            v[:] = 0
            dt *= 0.5
            alpha, npos = 0.1, 0
        v += F * dt
        x = x + v * dt
        U, F, nc = energy_forces(x, rad, L, rmax)
        if U / len(x) < 1e-16 or np.abs(F).max() < ftol:
            break
    return x, U, nc, it


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out")
    ap.add_argument("--box", type=float, nargs=3, required=True, help="target box (nm) at the nominal radii")
    ap.add_argument("--r0", type=float, default=105.0)
    ap.add_argument("--poly", type=float, default=0.07)
    ap.add_argument("--phi-start", type=float, default=0.62, help="approximate phi_J, used to choose N")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    sub = np.array([a.r0 * (1 - a.poly), a.r0, a.r0 * (1 + a.poly)])
    Lt = np.asarray(a.box)
    n = int(round(a.phi_start * Lt.prod() / (4 / 3 * np.pi * np.sum([0.25, 0.5, 0.25] * sub ** 3))))
    r_nom = sub[rng.choice(3, size=n, p=[0.25, 0.5, 0.25])]
    # work in a fixed box L = Lt and scale radii: rad = s * r_nom
    L = Lt.copy()
    x = rng.uniform(0, 1, (n, 3)) * L
    vol = 4 / 3 * np.pi * np.sum(r_nom ** 3)
    phi = lambda s: s ** 3 * vol / L.prod()
    s_of = lambda p: (p * L.prod() / vol) ** (1 / 3)
    t0 = time.time()
    p_lo, p_hi, x_lo = 0.30, None, x
    p = 0.30
    step = 0.02
    while True:
        rad = s_of(p) * r_nom
        xt, U, nc, it = fire(x_lo.copy(), rad, L, rad.max())
        jammed = U / n > 1e-14
        print(f"phi {p:.5f}: U/N {U / n:.3e}, contacts/particle {2 * nc / n:.2f}, FIRE it {it}, {time.time() - t0:.0f} s",
              flush=True)
        if jammed:
            p_hi = p
        else:
            p_lo, x_lo = p, xt
        if p_hi is None:
            p = min(p + step, 0.70)
        else:
            if p_hi - p_lo < 5e-4:
                break
            p = 0.5 * (p_lo + p_hi)
    # final: the last unjammed packing at p_lo, radii scaled so particles (just) touch: rescale to nominal radii
    s = s_of(p_lo)
    pos = (x_lo % L) / s  # box in units where radii are nominal
    Lf = L / s
    rad = r_nom
    # contacts at the jamming point (gap < 0.5% of the sum of radii)
    tree = cKDTree(pos, boxsize=Lf)
    pr = tree.query_pairs(2 * rad.max() * 1.005, output_type="ndarray")
    d = pos[pr[:, 0]] - pos[pr[:, 1]]
    d -= Lf * np.round(d / Lf)
    gap = np.linalg.norm(d, axis=1) / (rad[pr[:, 0]] + rad[pr[:, 1]]) - 1
    zc = 2 * np.sum(gap < 0.005) / n
    print(f"jammed: phi_J {p_lo:.4f} (N {n}), box {Lf.round(1)} nm, contacts (gap < 0.5%) per particle {zc:.2f}, "
          f"min gap {gap.min():.2e}")
    f = gsd.hoomd.Frame()
    f.configuration.box = [*Lf, 0, 0, 0]
    types = [f"L{r:.0f}" for r in sub]
    f.particles.N = n
    f.particles.types = types
    f.particles.typeid = np.array([types.index(f"L{r:.0f}") for r in rad], np.uint32)
    f.particles.position = (pos - Lf / 2).astype(np.float32)
    f.particles.diameter = (2 * rad).astype(np.float32)
    f.particles.charge = np.full(n, -20.0, np.float32)
    f.particles.mass = np.ones(n, np.float32)
    with gsd.hoomd.open(a.out, "w") as fo:
        fo.append(f)


if __name__ == "__main__":
    main()
