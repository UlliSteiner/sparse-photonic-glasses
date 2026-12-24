#!/usr/bin/env python
"""Tidy3D phi scan (Fig. 5 set-up: d 194 nm scale, dispersive PS, light from air, black backing, 2.7 um) vs the
Meep phi scan (Fig. 3 set-up). Writes t3d_phi_scan.png/pdf and t3d_phi_scan.json."""
import json, sys
from pathlib import Path
import numpy as np
H = Path(__file__).parent; sys.path.insert(0, str(H.parent / 'paper_figs_v2'))
from style import plt, CM, W2, panel, colour, swatch, OPT
M = json.load(open(H / 'phi_scan.json'))
def t3d(p, key):
    d = [np.genfromtxt(OPT + f'tidy3d/phiscan{p}_194air_s20_{q}_RT.csv', delimiter=',', names=True) for q in 'xy']
    return d[0]['wavelength_um'] * 1000, (d[0][key] + d[1][key]) / 2
out = {}
fig, axs = plt.subplots(1, 2, figsize=(W2, 5.4 * CM), gridspec_kw=dict(width_ratios=[1.6, 1], wspace=0.3, left=0.07, right=0.98, bottom=0.2, top=0.8))
cm = plt.get_cmap('viridis'); ps = ('0.15', '0.20', '0.25', '0.30', '0.35', '0.385', '0.40', '0.45', '0.50', '0.55', '0.60')
for i, p in enumerate(ps):
    w, R = t3d(p, 'R'); _, Rs = t3d(p, 'R_spec'); c = colour(w, R); red = (w > 650) & (w < 750); j = np.argmax(R)
    out[p] = dict(C=float(c['C']), hue=float(c['h']), L=float(c['L']), xy=[float(v) for v in c['xy']], R_peak=float(R[j]), lam_peak=float(w[j]),
                  R_red=float(R[red].mean()), R_red_spec=float(Rs[red].mean()), R_red_diff=float((R - Rs)[red].mean()), C_meep=M.get(p, {}).get('C', np.nan))
    col = cm(i / (len(ps) - 1))
    axs[0].plot(w, R, color=col, lw=1.0, label=f'$\\varphi$ = {p}')
    swatch(axs[0], c['rgb'], (0.012 + 0.089 * i, 1.03, 0.082, 0.1), None)
    axs[0].text(0.012 + 0.089 * i + 0.041, 1.08, f'{c["C"]:.1f}', transform=axs[0].transAxes, ha='center', va='center', fontsize=5.2, color='w', zorder=6)
axs[0].set_xlim(400, 800); axs[0].set_xlabel('Wavelength (nm)'); axs[0].set_ylabel('Reflectance'); axs[0].set_ylim(0, 0.66); axs[0].legend(fontsize=4.8, ncol=3, loc='upper right', columnspacing=0.8, handlelength=1.2)
f = [float(p) for p in ps]
axs[1].plot(f, [out[p]['C'] for p in ps], 'o-', color='k', ms=3, label='Tidy3D: air side, black backing')
mp_ = [p for p in ps if p in M]; axs[1].plot([float(p) for p in mp_], [out[p]['C_meep'] for p in mp_], 's--', color='0.55', ms=3, label='Meep: on glass, glass side')
axs[1].set_xlabel('Volume fraction $\\varphi$'); axs[1].set_ylabel('Chroma C*'); axs[1].legend(fontsize=5)
panel(axs[0], 'A', x=-0.1, y=1.15); panel(axs[1], 'B', x=-0.25, y=1.15)
fig.savefig(H / 't3d_phi_scan.png', dpi=300); fig.savefig(H / 't3d_phi_scan.pdf')
json.dump(out, open(H / 't3d_phi_scan.json', 'w'), indent=1)
for p in ps:
    o = out[p]; print(f"phi {p}: C* {o['C']:.1f} (Meep {o['C_meep']:.1f}), hue {o['hue']:.0f}, L* {o['L']:.1f}, R_peak {o['R_peak']:.3f} at {o['lam_peak']:.0f} nm, "
                      f"red R {o['R_red']:.3f} = spec {o['R_red_spec']:.3f} + diff {o['R_red_diff']:.3f}, xy {o['xy'][0]:.3f} {o['xy'][1]:.3f}")
