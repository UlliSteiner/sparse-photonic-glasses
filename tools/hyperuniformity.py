#!/usr/bin/env python
"""Small-k structure factor S(k) and spectral density chi_V(k) of sphere packings (hyperuniformity test).

Periodic axes: exact allowed wavevectors. Non-periodic axes (film normal, walled MD boxes): sub-window with a Hann
taper and analytic subtraction of the window's own transform (mean-density term), k on the window's grid.
Hyperuniformity index H = S(k->0)/S(k_peak) from a fit S = a + b k^2 over k < 0.45 k_peak (same for chi_V).
Effectively hyperuniform: H < 1e-3; nearly: ~1e-2; liquid-like: > 1e-2 (hard-sphere liquid at phi 0.45: ~0.025).
"""
import numpy as np


def hann_ft(k, W, n=4001):
    x = np.linspace(0, W, n)
    w = np.sin(np.pi * x / W) ** 2
    return np.trapezoid(w[None, :] * np.exp(1j * np.outer(k, x)), x, axis=1)


def sk(p, r, lo, hi, per, klow=0.016, kpk=(0.02, 0.045), npk=6000, seed=0):
    """All window-grid wavevectors with |k| < klow, plus npk random grid wavevectors with kpk[0] <= |k| < kpk[1]
    (to locate the peak). p (N,3), r radii, window lo..hi, per[i] True if that axis is periodic over hi-lo."""
    W = hi - lo
    p = p.copy()
    for a in range(3):  # wrap periodic axes (simulation output may be unwrapped)
        if per[a]:
            p[:, a] = lo[a] + (p[:, a] - lo[a]) % W[a]
    inside = np.all((p >= lo) & (p < hi), axis=1)
    p, r = p[inside] - lo, r[inside]
    w = np.ones(len(p))
    for a in range(3):
        if not per[a]:
            w *= np.sin(np.pi * p[:, a] / W[a]) ** 2
    dk = 2 * np.pi / W
    nm = np.ceil(kpk[1] / dk).astype(int)
    n = np.stack(np.meshgrid(*[np.arange(-m, m + 1) for m in nm], indexing="ij"), -1).reshape(-1, 3)
    k = n * dk
    km = np.linalg.norm(k, axis=1)
    low = (km > 0) & (km < klow)
    pk = np.flatnonzero((km >= kpk[0]) & (km < kpk[1]))
    pk = np.random.default_rng(seed).choice(pk, min(npk, len(pk)), replace=False)
    k = np.vstack([k[low], k[pk]])
    km = np.linalg.norm(k, axis=1)
    vol = np.prod(W)
    rho = len(p) / vol
    vfrac = (4 / 3 * np.pi * r ** 3).sum() / vol
    S = np.empty(len(k))
    chi = np.empty(len(k))
    for i0 in range(0, len(k), 300):
        kk = k[i0:i0 + 300]
        kn = np.linalg.norm(kk, axis=1)
        ph = np.exp(1j * (p @ kk.T))
        kr = np.outer(r, kn)
        m = 4 * np.pi * (np.sin(kr) - kr * np.cos(kr)) / kn[None, :] ** 3
        A = w @ ph
        B = (w[:, None] * m * ph).sum(0)
        mt = np.ones(len(kk), complex)
        for a in range(3):
            if per[a]:
                mt *= np.where(np.abs(kk[:, a]) < 1e-12, W[a], 0.0)
            else:
                mt *= hann_ft(kk[:, a], W[a])
        S[i0:i0 + 300] = np.abs(A - rho * mt) ** 2 / (w ** 2).sum()
        chi[i0:i0 + 300] = np.abs(B - vfrac * mt) ** 2 / (w ** 2).sum() * len(p) / vol
    return k, km, S, chi, len(p)


def shells(km, y, dk):
    b = np.round(km / dk).astype(int)
    u = np.unique(b)
    return np.array([km[b == i].mean() for i in u]), np.array([y[b == i].mean() for i in u])


def H(kc, yc):
    kp = kc[np.argmax(yc)]
    s = kc < 0.45 * kp
    A = np.vstack([np.ones(s.sum()), kc[s] ** 2]).T
    a = np.linalg.lstsq(A, yc[s], rcond=None)[0][0]
    return max(a, 0) / yc.max(), kp, yc[s][:3] / yc.max(), kc[s][:3] / kp
