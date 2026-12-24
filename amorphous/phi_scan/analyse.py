#!/usr/bin/env python
"""Colour of the frozen charged liquid against volume fraction (Meep films from prepare.py; phi = 0.50 falls back to the
Fig. 3 film glass_yk30repel_PS if film_0.50 was not run). Writes phi_scan.png/pdf and phi_scan.json."""
import json, sys
from pathlib import Path
import numpy as np
H = Path(__file__).parent; sys.path.insert(0, str(H.parent / 'paper_figs_v2'))
from style import plt, CM, W2, panel, colour, swatch, OPT
S = json.load(open(H / 'summary.json'))
def load(p):
    if p == '0.50' and not (H / 'film_0.50_x.npz').exists():
        x, y = (np.load(OPT + f'glass_yk30repel_PS_{q}.npz') for q in 'xy')
    else:
        x, y = (np.load(H / f'film_{p}_{q}.npz') for q in 'xy')
    w = x['wavelength_um'] * 1000; o = np.argsort(w); return w[o], ((x['R'] + y['R']) / 2)[o]
phis = sorted(S); out = {}
fig, axs = plt.subplots(1, 4, figsize=(W2, 5.2 * CM), gridspec_kw=dict(width_ratios=[1.6, 1, 1, 1], wspace=0.55, left=0.065, right=0.985, bottom=0.2, top=0.8))
cm = plt.get_cmap('viridis')
for i, p in enumerate(phis):
    w, R = load(p); c = colour(w, R); col = cm(i / (len(phis) - 1))
    m = (w > 400) & (w < 780); j = np.argmax(np.where(m, R, 0))
    out[p] = dict(S[p], C=float(c['C']), hue=float(c['h']), L=float(c['L']), R_peak=float(R[j]), lam_R_peak=float(w[j]),
                  R_red650_750=float(R[(w > 650) & (w < 750)].mean()))
    axs[0].plot(w, R, color=col, lw=1.0, label=f'$\\varphi$ = {float(p):.2f}, $d$ = {S[p]["d_mean_scaled"]:.0f} nm')
    swatch(axs[0], c['rgb'], (0.02 + 0.196 * i, 1.03, 0.17, 0.1), None)
    axs[0].text(0.02 + 0.196 * i + 0.085, 1.08, f'{c["C"]:.1f}', transform=axs[0].transAxes, ha='center', va='center', fontsize=5.2, color='w', zorder=6)
axs[0].set_xlim(400, 780); axs[0].set_xlabel('Wavelength (nm)'); axs[0].set_ylabel('Reflectance'); axs[0].legend(fontsize=5, loc='upper right')
f = [float(p) for p in phis]
axs[1].plot(f, [out[p]['C'] for p in phis], 'o-', color='k', ms=3); axs[1].set_xlabel('Volume fraction $\\varphi$'); axs[1].set_ylabel('Chroma C*')
axs[2].plot(f, [out[p]['peak'] for p in phis], 'o-', color='k', ms=3, label='$S_V$ peak')
axs[3].plot(f, [out[p]['S_red700'] for p in phis], 'o-', color='k', ms=3); axs[3].set_ylabel('$S_V$ at red backscattering (700 nm)', fontsize=5.5); axs[3].set_xlabel('Volume fraction $\\varphi$')
axs[2].set_xlabel('Volume fraction $\\varphi$'); axs[2].set_ylabel('$S_V$ peak height')
for a, l in zip(axs, 'ABCD'): panel(a, l, x=-0.3 if l != 'A' else -0.13, y=1.15)
fig.savefig(H / 'phi_scan.png', dpi=300); fig.savefig(H / 'phi_scan.pdf')
json.dump(out, open(H / 'phi_scan.json', 'w'), indent=1)
for p in phis:
    o = out[p]; print(f"phi {p}: d {o['d_mean_scaled']:.0f} nm, C* {o['C']:.1f}, hue {o['hue']:.0f}, L* {o['L']:.1f}, R_peak {o['R_peak']:.3f} at {o['lam_R_peak']:.0f} nm, "
                      f"R(650-750) {o['R_red650_750']:.3f}, S_V peak {o['peak']:.2f}, S_red {o['S_red700']:.3f}")
