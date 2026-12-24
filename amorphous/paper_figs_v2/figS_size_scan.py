"""SI figure: offline size scan of the absorbing PGs (phi045/sizeopt/offline_size2.json) with the FDTD results at the
sizes used (stars). Diameters in the unit convention are scaled by the slab factor S to film means. Each model curve is
shifted by a constant so that it passes through the FDTD result at the size used (offsets printed; all <= 1.3 units),
i.e. the curves show the size dependence predicted by the model, anchored to FDTD.
PR 254 star: headline FDTD value with the non-absorbing red tail (51.9)."""
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from style import AM, OUT
o = json.load(open(AM + 'phi045/sizeopt/offline_size2.json')); S = 0.9783505738683649
fdtd = {'green_CdS': 60.8, 'green_lutein': 67.8, 'red_CdSSe': 47.1, 'red_PR254': 51.9}
col = {'green_CdS': '#2e9b3e', 'green_lutein': '#8fae1b', 'red_CdSSe': '#d03030', 'red_PR254': '#8a2050'}
lab = {'green_CdS': 'green, CdS', 'green_lutein': 'green, lutein', 'red_CdSSe': 'red, CdSSe', 'red_PR254': 'red, PR 254'}
fig, ax = plt.subplots(figsize=(8.7 / 2.54, 6 / 2.54)); hd = []
for k in ('green_lutein', 'green_CdS', 'red_PR254', 'red_CdSSe'):
    v = o[k]; d0, C0, h0 = v['calib']; off = fdtd[k] - C0
    r = np.array(sorted([tuple(x[:3]) for x in v['rows']] + [(d0, C0, h0)])); d = r[:, 0] * S; Cs = r[:, 1] + off
    ok = (r[:, 2] >= 105) & (r[:, 2] <= 150) if k.startswith('green') else (r[:, 2] <= 30) | (r[:, 2] >= 350)
    grid = np.abs(r[:, 0] - d0) > 1e-6                                     # markers only on the 5 nm grid
    ax.plot(d, Cs, '-', color=col[k], lw=0.6, alpha=0.5)
    ax.plot(np.where(ok, d, np.nan), np.where(ok, Cs, np.nan), '-', color=col[k], lw=0.9)
    ax.plot(d[ok & grid], Cs[ok & grid], 'o', color=col[k], ms=2)
    hd.append(plt.Line2D([], [], color=col[k], marker='o', ms=2, lw=0.9, label=lab[k]))
    ax.plot(d0 * S, fdtd[k], '*', color=col[k], ms=8, mec='k', mew=0.4, zorder=5)
    print(f'{k}: offset {off:+.1f}, FDTD at d {d0 * S:.0f} nm, curve max in window {Cs[ok].max():.1f} at {d[ok][np.argmax(Cs[ok])]:.0f} nm')
ax.set_xlabel('mean film diameter $d$ (nm)', fontsize=7); ax.set_ylabel('$C$*', fontsize=7); ax.tick_params(labelsize=6)
ax.set_xlim(195, 300); ax.set_ylim(0, 75); ax.legend(handles=hd, fontsize=6, loc='lower right', frameon=False)
fig.tight_layout(); fig.savefig(OUT + 'FigS_size_scan.pdf'); fig.savefig(OUT + 'FigS_size_scan.png', dpi=200)
print('wrote FigS_size_scan')
