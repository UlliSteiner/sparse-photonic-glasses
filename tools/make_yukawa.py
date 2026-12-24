#!/usr/bin/env python
"""Charged-colloid route to a strongly correlated (near-stealthy) amorphous packing, then arrest.

Stage 1 (repel): polydisperse hard spheres with screened-Coulomb (Yukawa, linear superposition) repulsion
    U_ij/kT = lB_psi * a_i a_j / r * exp(-kappa (r - a_i - a_j)),   lB_psi = 4 pi eps eps0 psi^2 / kT
    (water, psi = surface potential; 20 mV -> 0.845 /nm, ~44 kT at contact for a = 105 nm), NVT Monte Carlo.
Stage 2 (lock): repulsion off, short-range attraction on (square well depth eps_lock kT, range h_lock nm
    surface gap) as after adding salt or the oppositely charged partner; diffusive MC for a limited number of
    sweeps (step 3 nm, ~125 MD steps/sweep in the PACS-MC calibration), spheres stick to their neighbours.

Writes OUT_repel.gsd and OUT_lock.gsd.

  python make_yukawa.py out --box 3974.7 3974.7 3279.1 --phi 0.50 --debye 100 --sweeps 20000 --lock-sweeps 2000
"""
import argparse
import math
import time

import gsd.hoomd
import numpy as np
from numba import njit
from scipy.spatial import cKDTree

import make_mrj as M


@njit(cache=True)
def _u(i, xi, x, rad, L, nstart, nlist, mode, A, kappa, rc, eps, hw):
    e = 0.0
    ri = rad[i]
    for k in range(nstart[i], nstart[i + 1]):
        j = nlist[k]
        d0 = x[j, 0] - xi[0]
        d1 = x[j, 1] - xi[1]
        d2 = x[j, 2] - xi[2]
        d0 -= L[0] * round(d0 / L[0])
        d1 -= L[1] * round(d1 / L[1])
        d2 -= L[2] * round(d2 / L[2])
        r = math.sqrt(d0 * d0 + d1 * d1 + d2 * d2)
        h = r - ri - rad[j]
        if h < 0.0:
            return 1e30
        if mode == 0:
            if r < rc:
                e += A * ri * rad[j] / r * math.exp(-kappa * h)
        elif mode == 2:
            # PACSim potential: B R_h ln(1 + exp(-h/lambda)) + Alexander-de Gennes brush (L = 10 nm, sigma 0.09 /nm^2)
            if r < rc:
                rh = 2.0 / (1.0 / ri + 1.0 / rad[j])
                e += A * rh * math.log(1.0 + math.exp(-kappa * h))
                if h < 2.0 * hw:
                    xh = h / (2.0 * hw)
                    e += 0.0387831 * rh * hw * hw * (28.0 * (xh ** -0.25 - 1.0) + 20.0 / 11.0 * (1.0 - xh ** 2.75) + 12.0 * (xh - 1.0))
        else:
            if h < hw:
                e -= eps
    return e


@njit(cache=True)
def _sweeps(nsw, x, rad, L, nstart, nlist, mode, A, kappa, rc, eps, hw, dx, x_ref, skin, seed):
    np.random.seed(seed)
    n = x.shape[0]
    acc = 0
    for s in range(nsw):
        for t in range(n):
            i = np.random.randint(n)
            xn = x[i].copy()
            for q in range(3):
                xn[q] += dx * (2 * np.random.random() - 1)
            e0 = _u(i, x[i], x, rad, L, nstart, nlist, mode, A, kappa, rc, eps, hw)
            e1 = _u(i, xn, x, rad, L, nstart, nlist, mode, A, kappa, rc, eps, hw)
            if e1 < 1e29 and (e1 <= e0 or np.random.random() < math.exp(e0 - e1)):
                x[i] = xn
                acc += 1
        mx = 0.0
        for i in range(n):
            dd = (x[i, 0] - x_ref[i, 0]) ** 2 + (x[i, 1] - x_ref[i, 1]) ** 2 + (x[i, 2] - x_ref[i, 2]) ** 2
            mx = max(mx, dd)
        if math.sqrt(mx) > skin / 2:
            return s + 1, acc
    return nsw, acc


def nlist_of(x, L, rc):
    tree = cKDTree(x % L, boxsize=L)
    pr = tree.query_pairs(rc, output_type="ndarray")
    pr = np.vstack([pr, pr[:, ::-1]])
    pr = pr[np.lexsort((pr[:, 1], pr[:, 0]))]
    return np.searchsorted(pr[:, 0], np.arange(len(x) + 1)).astype(np.int64), pr[:, 1].astype(np.int64)


def run(x, rad, L, nsw, mode, A, kappa, rc, eps, hw, dx, seed, label, t0, nrep=10):
    skin = 30.0
    done, acc_t = 0, 0
    rep = max(1, nsw // nrep)
    nxt = rep
    while done < nsw:
        nstart, nlist = nlist_of(x, L, (rc if mode != 1 else 2 * rad.max() + hw) + skin)
        seed += 1
        k, acc = _sweeps(min(500, nsw - done), x, rad, L, nstart, nlist, mode, A, kappa, rc, eps, hw, dx, x.copy(),
                         skin, seed)
        x %= L
        done += k
        acc_t += acc
        if done >= nxt or done >= nsw:
            print(f"{label} sweep {done}: acceptance {acc / (k * len(x)):.2f}, {time.time() - t0:.0f} s", flush=True)
            nxt += rep
    return x, seed


def write(fn, x, rad, tid, sub, L):
    f = gsd.hoomd.Frame()
    f.configuration.box = [*L, 0, 0, 0]
    f.particles.N = len(x)
    f.particles.types = [f"L{r:.0f}" for r in sub]
    f.particles.typeid = tid.astype(np.uint32)
    f.particles.position = (x % L - L / 2).astype(np.float32)
    f.particles.diameter = (2 * rad).astype(np.float32)
    f.particles.charge = np.full(len(x), -20.0, np.float32)
    f.particles.mass = np.ones(len(x), np.float32)
    with gsd.hoomd.open(fn, "w") as fo:
        fo.append(f)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out")
    ap.add_argument("--box", type=float, nargs=3, required=True)
    ap.add_argument("--phi", type=float, default=0.50)
    ap.add_argument("--r0", type=float, default=105.0)
    ap.add_argument("--poly", type=float, default=0.07,
                    help="tri: relative step between the 3 sizes (1:2:1, s.d. = 0.707*poly); gauss: relative s.d.")
    ap.add_argument("--dist", choices=["tri", "gauss"], default="tri",
                    help="size distribution: tri-modal (default) or Gaussian truncated at 2.5 s.d.; "
                         "Gaussian radii are labelled with the 3 tri-modal type names by nearest size")
    ap.add_argument("--psi", type=float, default=20.0, help="surface potential magnitude (mV)")
    ap.add_argument("--debye", type=float, default=100.0, help="Debye length (nm)")
    ap.add_argument("--sweeps", type=int, default=20000)
    ap.add_argument("--dx", type=float, default=8.0)
    ap.add_argument("--lock-sweeps", type=int, default=2000)
    ap.add_argument("--lock-eps", type=float, default=10.0)
    ap.add_argument("--lock-range", type=float, default=10.0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--pacsim-potential", action="store_true", help="use PACSim's log-DLVO + brush form")
    ap.add_argument("--brush", type=float, default=10.0, help="brush length L for --pacsim-potential (nm)")
    ap.add_argument("--start", default=None, help="skip stage 1: lock this _repel.gsd")
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    sub = np.array([a.r0 * (1 - a.poly), a.r0, a.r0 * (1 + a.poly)])
    L = np.asarray(a.box, float)
    if a.dist == "tri":
        n = int(round(a.phi * L.prod() / (4 / 3 * np.pi * np.sum([0.25, 0.5, 0.25] * sub ** 3))))
        tid = rng.choice(3, size=n, p=[0.25, 0.5, 0.25])
        rad = sub[tid]
    else:
        def draw(m):
            z = rng.standard_normal(4 * m)
            return a.r0 * (1 + a.poly * z[np.abs(z) < 2.5][:m])
        n = int(round(a.phi * L.prod() / (4 / 3 * np.pi * np.mean(draw(200000) ** 3))))
        rad = draw(n)
        sub = np.array([a.r0 * 0.93, a.r0, a.r0 * 1.07])  # type labels as for the default tri-modal set
        tid = np.argmin(np.abs(rad[:, None] - sub[None, :]), axis=1)
        print(f"Gaussian radii: mean {rad.mean():.1f} nm, s.d. {rad.std() / rad.mean():.3f}, "
              f"range {rad.min():.1f}-{rad.max():.1f} nm", flush=True)
    A = 4 * np.pi * 78.5 * 8.854e-12 * (a.psi * 1e-3) ** 2 / (1.380649e-23 * 298) * 1e-9  # per nm
    kappa = 1 / a.debye
    mode0 = 0
    if a.pacsim_potential:
        A = 2 * np.pi * 80.0 * 8.854e-12 * (a.psi * 1e-3) ** 2 / (1.380649e-23 * 298) * 1e-9
        mode0 = 2
    rc = 2 * rad.max() + 6 * a.debye
    print(f"N {n}, phi {(4 / 3 * np.pi * rad ** 3).sum() / L.prod():.3f}, Debye {a.debye} nm, "
          f"U(contact, a=r0) {A * a.r0 / 2:.1f} kT, cutoff {rc:.0f} nm", flush=True)
    t0 = time.time()
    seed = a.seed * 1000
    if a.start:
        f0 = gsd.hoomd.open(a.start)[-1]
        x = (np.asarray(f0.particles.position, float) + L / 2) % L
        rad = np.asarray(f0.particles.diameter, float) / 2
        tid = np.asarray(f0.particles.typeid)
        if a.sweeps > 0:
            x, seed = run(x, rad, L, a.sweeps, mode0, A, kappa, rc, 0.0, a.brush, a.dx, seed, "repel", t0)
            write(a.out + "_repel.gsd", x, rad, tid, sub, L)
    else:
        x = rng.uniform(0, 1, (n, 3)) * L
        x, *_ = M.fire(x, rad, L, rad.max(), maxit=200000)
        x %= L
        x, seed = run(x, rad, L, a.sweeps, mode0, A, kappa, rc, 0.0, a.brush, a.dx, seed, "repel", t0)
        write(a.out + "_repel.gsd", x, rad, tid, sub, L)
    x, seed = run(x, rad, L, a.lock_sweeps, 1, A, kappa, rc, a.lock_eps, a.lock_range, 3.0, seed, "lock", t0, nrep=4)
    write(a.out + "_lock.gsd", x, rad, tid, sub, L)
    print(f"wrote {a.out}_repel.gsd and {a.out}_lock.gsd, {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
