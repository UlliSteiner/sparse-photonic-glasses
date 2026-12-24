#!/usr/bin/env python
"""Volume-weighted structure factor S_V(k) = chi_V(k) / (rho <v^2>) of polydisperse sphere packings (equal to S(k) for
monodisperse spheres), shell-averaged, from periodic GSD boxes (lateral axes always periodic; z periodic unless
--z-open, then only in-plane k are used). Reports peak height/position/width (in k d, d = mean diameter), the low-k
mean (k d < 1.5) and S_V at the backscattering wavevector q = 4 pi n_eff / lambda for given wavelengths."""
import argparse

import gsd.hoomd
import numpy as np


def sv(fn, keep_prefix="L", zopen=False, kdmax=9.0, per_shell=400, seed=0):
    f = gsd.hoomd.open(fn)[-1]
    L = np.asarray(f.configuration.box[:3], float)
    p = np.asarray(f.particles.position, float)
    d = np.asarray(f.particles.diameter, float)
    t = np.array(f.particles.types)[f.particles.typeid]
    m = np.char.startswith(t.astype(str), keep_prefix)
    p, d = p[m], d[m]
    p = (p + L / 2) % L
    v = np.pi / 6 * d ** 3
    dm = d.mean()
    dk = 2 * np.pi / L
    kmax = kdmax / dm
    nm = np.ceil(kmax / dk).astype(int)
    if zopen:
        nm[2] = 0
    n = np.stack(np.meshgrid(*[np.arange(-q, q + 1) for q in nm], indexing="ij"), -1).reshape(-1, 3)
    half = (n[:, 0] > 0) | ((n[:, 0] == 0) & (n[:, 1] > 0)) | ((n[:, 0] == 0) & (n[:, 1] == 0) & (n[:, 2] > 0))
    k = n[half] * dk
    km = np.linalg.norm(k, axis=1)
    sel = (km > 0) & (km <= kmax)
    k, km = k[sel], km[sel]
    w = 0.1 / dm
    sh = np.round(km / w).astype(int)
    rng = np.random.default_rng(seed)
    idx = np.concatenate([(lambda ii: ii if len(ii) <= per_shell else rng.choice(ii, per_shell, replace=False))(np.flatnonzero(sh == s))
                          for s in np.unique(sh)])
    k, km, sh = k[idx], km[idx], sh[idx]
    S = np.empty(len(k))
    for s in range(0, len(k), 400):
        S[s:s + 400] = np.abs((v[:, None] * np.exp(-1j * (p @ k[s:s + 400].T))).sum(0)) ** 2 / (v ** 2).sum()
    us = np.unique(sh)
    kd = np.array([km[sh == u].mean() for u in us]) * dm
    Sm = np.array([S[sh == u].mean() for u in us])
    phi = v.sum() / L.prod()
    return kd, Sm, phi, dm


def summary(kd, Sm, phi, dm, lams, neff):
    Ss = np.convolve(Sm, np.ones(3) / 3, "same")
    i = np.argmax(np.where(kd > 4, Ss, 0))
    half = 1 + (Ss[i] - 1) / 2
    lo = i
    while lo > 0 and Ss[lo] > half:
        lo -= 1
    hi = i
    while hi < len(Ss) - 1 and Ss[hi] > half:
        hi += 1
    low = Sm[kd < 1.5].mean()
    q = {lam: np.interp(4 * np.pi * neff / lam * dm, kd, Ss) for lam in lams}
    return dict(phi=phi, peak=Ss[i], kpk=kd[i], width=kd[hi] - kd[lo], low=low, q=q)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("items", nargs="+", help="label=file.gsd[:zopen]")
    ap.add_argument("--neff", type=float, default=1.26)
    ap.add_argument("--plot", default=None)
    a = ap.parse_args()
    lams = (440, 550, 700)
    curves = []
    print(f"{'structure':26s} {'phi':>5s} {'S_pk':>5s} {'kd_pk':>5s} {'dkd':>5s} {'S(kd<1.5)':>9s} " +
          " ".join(f"S(q,{l})" for l in lams))
    for it in a.items:
        lab_, fn = it.split("=", 1)
        zo = fn.endswith(":zopen")
        fn = fn.replace(":zopen", "")
        kd, Sm, phi, dm = sv(fn, zopen=zo)
        s = summary(kd, Sm, phi, dm, lams, a.neff)
        curves.append((lab_, kd, Sm))
        print(f"{lab_:26s} {s['phi']:5.3f} {s['peak']:5.2f} {s['kpk']:5.2f} {s['width']:5.2f} {s['low']:9.3f} " +
              " ".join(f"{s['q'][l]:8.3f}" for l in lams), flush=True)
    if a.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(6.5, 4))
        for lab_, kd, Sm in curves:
            ax.plot(kd, Sm, label=lab_)
        ax.set_xlabel("k d"); ax.set_ylabel("S_V(k)"); ax.set_xlim(0, 9); ax.legend(fontsize=8)
        fig.tight_layout(); fig.savefig(a.plot, dpi=130)
