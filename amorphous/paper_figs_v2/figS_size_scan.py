"""SI figure: offline size scan of the absorbing PGs (phi045/sizeopt/offline_size2.json) with the FDTD results at the
sizes used (stars). Diameters in the unit convention are scaled by the slab factor S to film means.
PR 254 star: headline FDTD value with the non-absorbing red tail (51.9; 49.7 with the ruled-out absorbing tail)."""
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from style import AM, OUT
o = json.load(open(AM + 'phi045/sizeopt/offline_size2.json')); S = 0.9783505738683649
fdtd = {'green_CdS': (232.6, 60.8), 'red_CdSSe': (265.2, 47.1), 'red_PR254': (270.2, 51.9)}
col = {'green_CdS': '#2e9b3e', 'red_CdSSe': '#d03030', 'red_PR254': '#8a2050'}; lab = {'green_CdS': 'green, CdS', 'red_CdSSe': 'red, CdSSe', 'red_PR254': 'red, PR 254'}
fig, ax = plt.subplots(figsize=(8.7 / 2.54, 6 / 2.54))
for k, v in o.items():
    r = np.array(v['rows']); d = r[:, 0] * S; ok = (r[:, 2] >= 105) & (r[:, 2] <= 150) if k.startswith('green') else (r[:, 2] <= 30) | (r[:, 2] >= 350)
    ax.plot(d, r[:, 1], '-', color=col[k], lw=0.6, alpha=0.5); ax.plot(d[ok], r[ok, 1], 'o-', color=col[k], ms=2, lw=0.9, label=lab[k])
    ax.plot(fdtd[k][0] * S, fdtd[k][1], '*', color=col[k], ms=8, mec='k', mew=0.4)
ax.set_xlabel('mean film diameter d (nm)', fontsize=7); ax.set_ylabel('C*', fontsize=7); ax.tick_params(labelsize=6)
ax.set_xlim(195, 300); ax.set_ylim(0, 68); ax.legend(fontsize=6, loc='lower right', frameon=False)
fig.tight_layout(); fig.savefig(OUT + 'FigS_size_scan.pdf'); fig.savefig(OUT + 'FigS_size_scan.png', dpi=200)
print('wrote FigS_size_scan')
