#!/usr/bin/env python
"""Stealthy hyperuniform packing of polydisperse hard spheres by collective-coordinate optimisation.

Minimises   Phi = sum_{0<|k|<K} |rho_V(k)|^2 / sum_j m_j(k)^2   +   w * sum_{overlapping pairs} (1 - d_ij/sigma_ij)^2
with rho_V(k) = sum_j m_j(k) exp(i k.r_j) and m_j(k) the sphere form factor (volume-weighted density). Phi = 0 means
the volume-fraction spectral density chi_V(k) vanishes for all k < K (stealthy in the two-phase sense relevant to
optics) and there are no overlaps. k runs over the box's allowed wavevectors in a half space.
chi = M / (3 N) (M = number of constrained independent k): chi < 0.5 gives disordered stealthy states.

Start: overlap-free random packing (FIRE, as in make_mrj.py). Optimiser: L-BFGS (scipy), overlap weight ramped.

  python make_stealthy.py out.gsd --box 3974.7 3974.7 3279.1 --phi 0.50 --chi 0.30
"""
import argparse
import math
import time

import gsd.hoomd
import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree

import make_mrj as M


def kvectors(L, K):
    nm = np.floor(K * L / (2 * np.pi)).astype(int)
    n = np.stack(np.meshgrid(*[np.arange(-m, m + 1) for m in nm], indexing="ij"), -1).reshape(-1, 3)
    # half space: first nonzero component positive
    half = (n[:, 0] > 0) | ((n[:, 0] == 0) & (n[:, 1] > 0)) | ((n[:, 0] == 0) & (n[:, 1] == 0) & (n[:, 2] > 0))
    k = n[half] * (2 * np.pi / L)
    return k[np.linalg.norm(k, axis=1) < K]


def formf(kn, r):
    x = np.outer(r, kn)
    return 4 * np.pi * (np.sin(x) - x * np.cos(x)) / kn[None, :] ** 3


class Obj:
    def __init__(self, rad, L, k, w):
        self.rad, self.L, self.k, self.w = rad, L, k, w
        kn = np.linalg.norm(k, axis=1)
        self.ur, self.tid = np.unique(rad, return_inverse=True)
        self.mt = formf(kn, self.ur)  # (ntypes, M)
        self.m = self.mt[self.tid]  # (N, M)
        self.norm = (self.m ** 2).sum(0)  # (M,)
        self.rc = 2 * rad.max()

    def stealth(self, x):
        ph = x @ self.k.T
        c, s = np.cos(ph), np.sin(ph)
        re = (self.m * c).sum(0)
        im = (self.m * s).sum(0)
        f = ((re ** 2 + im ** 2) / self.norm).sum()
        # d|rho|^2/dr_j = 2 m_j k (-re sin + im cos)
        g = 2 * (self.m * (-s * (re / self.norm)[None, :] + c * (im / self.norm)[None, :])) @ self.k
        return f, g, (re ** 2 + im ** 2) / self.norm

    def overlap(self, x):
        xs = x % self.L
        t = cKDTree(xs, boxsize=self.L)
        pr = t.query_pairs(self.rc, output_type="ndarray")
        g = np.zeros_like(x)
        if len(pr) == 0:
            return 0.0, g, 0
        d = xs[pr[:, 1]] - xs[pr[:, 0]]
        d -= self.L * np.round(d / self.L)
        dist = np.linalg.norm(d, axis=1)
        sig = self.rad[pr[:, 0]] + self.rad[pr[:, 1]]
        o = dist < sig
        pr, d, dist, sig = pr[o], d[o], dist[o], sig[o]
        h = 1 - dist / sig
        f = (h ** 2).sum()
        gg = (-2 * h / sig / dist)[:, None] * d  # d f / d x_j for j = second
        np.add.at(g, pr[:, 1], gg)
        np.add.at(g, pr[:, 0], -gg)
        return f, g, len(pr)

    def __call__(self, xf):
        x = xf.reshape(-1, 3)
        fs, gs, _ = self.stealth(x)
        fo, go, _ = self.overlap(x)
        return fs + self.w * fo, (gs + self.w * go).ravel()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out")
    ap.add_argument("--box", type=float, nargs=3, required=True)
    ap.add_argument("--phi", type=float, default=0.50)
    ap.add_argument("--chi", type=float, default=0.30)
    ap.add_argument("--r0", type=float, default=105.0)
    ap.add_argument("--poly", type=float, default=0.07)
    ap.add_argument("--rounds", type=int, default=8)
    ap.add_argument("--iters", type=int, default=3000, help="L-BFGS iterations per round")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--start", default=None,
                    help="start from this GSD (positions, radii and types kept; --phi ignored) instead of a random packing")
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    sub = np.array([a.r0 * (1 - a.poly), a.r0, a.r0 * (1 + a.poly)])
    L = np.asarray(a.box, float)
    n = int(round(a.phi * L.prod() / (4 / 3 * np.pi * np.sum([0.25, 0.5, 0.25] * sub ** 3))))
    tid = rng.choice(3, size=n, p=[0.25, 0.5, 0.25])
    rad = sub[tid]
    # K for the requested chi: number of half-space k-vectors = 3 N chi
    Mt = 3 * n * a.chi
    K = (Mt * 2 * (2 * np.pi) ** 3 / (4 / 3 * np.pi * L.prod())) ** (1 / 3)
    k = kvectors(L, K)
    print(f"N {n}, phi {(4 / 3 * np.pi * rad ** 3).sum() / L.prod():.3f}, K {K:.4f}/nm (sphere k_peak ~{2 * np.pi / (2 * a.r0 * 0.88):.4f}), "
          f"{len(k)} constrained k-vectors, chi {len(k) / (3 * n):.3f}", flush=True)
    t0 = time.time()
    if a.start:
        f0 = gsd.hoomd.open(a.start)[-1]
        x = (np.asarray(f0.particles.position, float) + L / 2) % L
        rad = np.asarray(f0.particles.diameter, float) / 2; tid = np.asarray(f0.particles.typeid); n = len(x)
        k = kvectors(L, K)   # K above came from the --phi estimate of n; recompute for the actual n
        Mt = 3 * n * a.chi; K = (Mt * 2 * (2 * np.pi) ** 3 / (4 / 3 * np.pi * L.prod())) ** (1 / 3); k = kvectors(L, K)
        print(f"start from {a.start}: N {n}, phi {(4 / 3 * np.pi * rad ** 3).sum() / L.prod():.3f}, K {K:.4f}/nm, "
              f"{len(k)} constrained k-vectors, chi {len(k) / (3 * n):.3f}", flush=True)
    else:
        x = rng.uniform(0, 1, (n, 3)) * L
        x, U, nc, it = M.fire(x, rad, L, rad.max(), maxit=200000)
        print(f"overlap-free start after {it} FIRE steps, {time.time() - t0:.0f} s", flush=True)
    ob = Obj(rad, L, k, 1.0)
    fs, _, Sk = ob.stealth(x)
    print(f"start: sum chi_V/norm over k<K {fs:.3e}, mean {Sk.mean():.3e}", flush=True)
    for rnd in range(a.rounds):
        ob.w = 10.0 ** min(rnd, 4) * 10
        res = minimize(ob, x.ravel(), jac=True, method="L-BFGS-B",
                       options=dict(maxiter=a.iters, maxcor=30, ftol=1e-16, gtol=1e-12))
        x = res.x.reshape(-1, 3) % L
        fs, _, Sk = ob.stealth(x)
        fo, _, no = ob.overlap(x)
        xs = x % L
        d, _ = cKDTree(xs, boxsize=L).query(xs, k=2)
        print(f"round {rnd}: w {ob.w:.0e}, iters {res.nit}, mean chi_V(k<K)/norm {Sk.mean():.2e} (max {Sk.max():.2e}), "
              f"overlapping pairs {no}, max overlap {fo and np.sqrt(fo):.1e}, {time.time() - t0:.0f} s", flush=True)
        if Sk.max() < 1e-6 and no == 0:
            break
    # final: remove residual overlaps by tiny FIRE with exact radii (keeps stealth to first order)
    if no:
        x, U, nc, it = M.fire(x, rad, L, rad.max(), maxit=20000)
        fs, _, Sk = ob.stealth(x)
        print(f"after overlap clean-up: mean chi_V(k<K)/norm {Sk.mean():.2e}, max {Sk.max():.2e}", flush=True)
    x %= L
    f = gsd.hoomd.Frame()
    f.configuration.box = [*L, 0, 0, 0]
    f.particles.N = n
    f.particles.types = [f"L{r:.0f}" for r in sub]
    f.particles.typeid = tid.astype(np.uint32)
    f.particles.position = (x - L / 2).astype(np.float32)
    f.particles.diameter = (2 * rad).astype(np.float32)
    f.particles.charge = np.full(n, -20.0, np.float32)
    f.particles.mass = np.ones(n, np.float32)
    with gsd.hoomd.open(a.out, "w") as fo:
        fo.append(f)
    print(f"wrote {a.out}, K {K:.4f}/nm, {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
