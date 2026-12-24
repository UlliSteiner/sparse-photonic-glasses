#!/usr/bin/env python
"""CIELAB colour of digitised literature photonic-glass spectra (literature/<key>/spectra.npz + meta.json)
compared with our simulated films (optics/*_x/_y.npz) and the A. graafi beetle spectra (beetle/*.npz).
Same pipeline as tools/film_colour.py (CIE 1931 2 deg, D65-like 6504 K blackbody, 400-780 nm).
Spectra that do not cover 400-780 nm are extended flat from their end values (flagged).
Also reports FWHM of the main peak and contrast = R_peak / mean R(650-750 nm) (or the red end of the spectrum)."""
import glob
import json
import os
import sys

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tools"))
from film_colour import L, xyz, lab  # noqa: E402


def colour(w, R):
    o = np.argsort(w)
    w, R = np.asarray(w, float)[o], np.asarray(R, float)[o]
    ok = np.isfinite(R)
    w, R = w[ok], R[ok]
    ext = w.min() > 405 or w.max() < 770
    Ri = np.interp(L, w, R)
    l, a, b = lab(xyz(Ri))
    mv = (L >= 400) & (L <= 720)
    l5, a5, b5 = lab(xyz(Ri * 0.5 / Ri[mv].max()))  # shape-only chroma: peak in 400-720 nm scaled to R = 0.5
    m = (w >= 410) & (w <= 720)
    Rs = np.convolve(R, np.ones(5) / 5, "same")
    i = np.flatnonzero(m)[np.argmax(Rs[m])]
    half = (Rs[i] + np.min(Rs[m])) / 2  # half height above the in-range minimum
    lo = i
    while lo > 0 and Rs[lo] > half:
        lo -= 1
    hi = i
    while hi < len(Rs) - 1 and Rs[hi] > half:
        hi += 1
    red = (w >= 650) & (w <= 750)
    bg = R[red].mean() if red.any() else R[-10:].mean()
    return dict(L=l, C=np.hypot(a, b), C5=np.hypot(a5, b5), h=np.degrees(np.arctan2(b, a)) % 360, peak=w[i], Rpk=Rs[i],
                fwhm=w[hi] - w[lo], contrast=Rs[i] / max(bg, 1e-4), ext=ext)


rows = []
for d in sorted(glob.glob(os.path.join(here, "*", "spectra.npz"))):
    key = os.path.basename(os.path.dirname(d))
    D = np.load(d)
    meta = {}
    mf = os.path.join(os.path.dirname(d), "meta.json")
    if os.path.exists(mf):
        mj = json.load(open(mf))
        lst = mj if isinstance(mj, list) else mj.get("curves", [])
        meta = {c.get("name"): c for c in lst if isinstance(c, dict)}
    for k in D.files:
        if k == "wavelength_nm":
            continue
        c = colour(D["wavelength_nm"], D[k])
        m = meta.get(k, {})
        absflag = str(m.get("absolute", m.get("absolute_reflectance", m.get("y_absolute", "?"))))
        rows.append(("lit", key, k, absflag, c))
opt = os.path.join(here, "..", "optics")
for p, n in [("glass_MRJ_PS", "MRJ 210 nm"), ("glass_stealth0.40_PS", "stealthy 0.40"), ("glass_PACSlock_PS", "PACS lock 210 nm"),
             ("glass_UVg12_PS", "UV lock dried"), ("glass_PACSlock194disp_PS", "PACS lock 194 nm disp.")]:
    x, y = np.load(os.path.join(opt, p + "_x.npz")), np.load(os.path.join(opt, p + "_y.npz"))
    rows.append(("ours", "sim", n, "True", colour(x["wavelength_um"] * 1000, (x["R"] + y["R"]) / 2)))
B = np.load(os.path.join(here, "..", "beetle", "fig1b_digitised.npz"))
for k in ("blue-violet (blue scale)", "cyan", "bright green (green scale)"):
    rows.append(("beetle", "graafi", k, "mirror", colour(B["wavelength_nm"], B[k])))
rows.sort(key=lambda r: -r[4][sys.argv[1] if len(sys.argv) > 1 else "C"])
print(f"{'src':6s} {'key':17s} {'curve':44s} {'abs':7s} {'C*':>5s} {'C*0.5':>5s} {'L*':>5s} {'hue':>4s} {'peak':>5s} {'Rpk':>5s} {'FWHM':>5s} {'ctr':>5s}")
for s, k, n, ab, c in rows:
    print(f"{s:6s} {k:17s} {n[:44]:44s} {ab[:7]:7s} {c['C']:5.1f} {c['C5']:5.1f} {c['L']:5.1f} {c['h']:4.0f} {c['peak']:5.0f} {c['Rpk']:5.2f} "
          f"{c['fwhm']:5.0f} {c['contrast']:5.1f}{' ext' if c['ext'] else ''}")
