#!/usr/bin/env python
"""Perceived colour of polarisation-averaged reflection spectra from meep_film_RT.py (PREFIX_x.npz, PREFIX_y.npz).

CIE 1931 2-degree standard observer and CIE illuminant D65, tabulated 380-780 nm in 1 nm steps
(cie1931_2deg_D65.npz next to this file, exported from colour-science). Until Dec 2026 this module used the analytic
Wyman-Sloan-Shirley fit and a 6504 K blackbody over 400-780 nm; that fit misplaces the spectral locus above ~650 nm,
but integrated film colours differed by <= 1.1 C*, <= 2 deg hue, <= 0.006 in xy (checked on 10 blue/red spectra).
Spectra are interpolated onto L; values outside the measured range are held at the end values. Reports Y, CIELAB L*, a*, b*, chroma C*,
hue angle and the wavelength of the (smoothed) reflection maximum, for total (R) and specular (R_spec) reflection.
Optionally writes colour swatches (sRGB) of the total reflection.

  python film_colour.py PREFIX:label [PREFIX:label ...] [--swatch out.png]
"""
import sys

import numpy as np


from pathlib import Path as _Path

_T = np.load(_Path(__file__).resolve().parent / "cie1931_2deg_D65.npz")
_WL = _T["wavelength_nm"].astype(float)


def cmf(lam):
    """CIE 1931 2-degree colour matching functions (tabulated, linear interpolation; 0 outside 380-780 nm)."""
    lam = np.asarray(lam, float)
    return tuple(np.interp(lam, _WL, _T[k], left=0.0, right=0.0) for k in ("xbar", "ybar", "zbar"))


def illum(lam):
    """CIE standard illuminant D65 (tabulated, relative spectral power)."""
    return np.interp(np.asarray(lam, float), _WL, _T["D65"])


L = np.arange(380, 781, 1.0)
X_, Y_, Z_ = cmf(L)
S = illum(L)


def xyz(R):
    k = 1 / np.sum(S * Y_)
    return np.array([k * np.sum(S * R * X_), k * np.sum(S * R * Y_), k * np.sum(S * R * Z_)])


W = xyz(np.ones_like(L))


def lab(v):
    f = lambda t: np.where(t > 0.008856, np.cbrt(t), 7.787 * t + 16 / 116)
    fx, fy, fz = f(v / W)
    return 116 * fy - 16, 500 * (fx - fy), 200 * (fy - fz)


def srgb(v):
    v = v / W[1]
    M = np.array([[3.2406, -1.5372, -0.4986], [-0.9689, 1.8758, 0.0415], [0.0557, -0.2040, 1.0570]])
    rgb = np.clip(M @ v, 0, 1)
    return np.where(rgb <= 0.0031308, 12.92 * rgb, 1.055 * rgb ** (1 / 2.4) - 0.055)


def spectrum(prefix, key):
    x, y = np.load(prefix + "_x.npz"), np.load(prefix + "_y.npz")
    w = x["wavelength_um"] * 1000
    o = np.argsort(w)
    return np.interp(L, w[o], ((x[key] + y[key]) / 2)[o])


def main():
    args = [s for s in sys.argv[1:] if not s.startswith("--")]
    sw = sys.argv[sys.argv.index("--swatch") + 1] if "--swatch" in sys.argv else None
    if sw in args:
        args.remove(sw)
    cols = []
    for spec in args:
        prefix, label = spec.split(":", 1) if ":" in spec else (spec, spec)
        for key in ["R", "R_spec"]:
            R = spectrum(prefix, key)
            v = xyz(R)
            l_, a_, b_ = lab(v)
            sm = np.convolve(R, np.ones(15) / 15, "same")
            pk = L[7:-7][np.argmax(sm[7:-7])]
            print(f"{label:28s} {key:6s}: Y {v[1]:.3f}  L* {l_:5.1f}  a* {a_:6.1f}  b* {b_:6.1f}  C* {np.hypot(a_, b_):5.1f}  "
                  f"hue {np.degrees(np.arctan2(b_, a_)) % 360:4.0f} deg  max {pk:.0f} nm")
            if key == "R":
                cols.append((label, srgb(v)))
    if sw:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(1.6 * len(cols), 2.0))
        for i, (lab_, c) in enumerate(cols):
            ax.add_patch(plt.Rectangle((i, 0), 0.9, 1, color=c))
            ax.text(i + 0.45, -0.08, lab_, ha="center", va="top", fontsize=7, wrap=True)
        ax.set_xlim(-0.1, len(cols)); ax.set_ylim(-0.5, 1.05); ax.axis("off")
        ax.set_title("reflected colour (total R, D65-like, black backing)", fontsize=8)
        fig.tight_layout(); fig.savefig(sw, dpi=150)
        print("wrote", sw)


if __name__ == "__main__":
    main()
