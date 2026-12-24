#!/usr/bin/env python
"""Parabolic fit C* = a + b phi + c phi^2 to the Tidy3D phi scan for 0.15 <= phi <= 0.40 (unweighted least squares;
parameter errors from the fit covariance and, as a check, with sigma = 1.5 C* per point, the Fig. 5C realisation spread).
Writes cstar_fit.png/pdf and cstar_fit.json."""
import json, sys
from pathlib import Path
import numpy as np
H = Path(__file__).parent; sys.path.insert(0, str(H.parent / 'paper_figs_v2'))
from style import plt, CM, W1, C
T = json.load(open(H / 't3d_phi_scan.json'))
ph = np.array(sorted(map(float, T))); key = {float(k): k for k in T}; Cs = np.array([T[key[p]]['C'] for p in ph])
m = (ph >= 0.15 - 1e-9) & (ph <= 0.40 + 1e-9); x, y = ph[m], Cs[m]
coef, cov = np.polyfit(x, y, 2, cov=True); c, b, a = coef
res = y - np.polyval(coef, x); dof = len(x) - 3; rms = np.sqrt((res ** 2).sum() / dof)
# optimum and its error (Monte Carlo over the covariance)
po = -b / (2 * c); Co = np.polyval(coef, po)
smp = np.random.default_rng(0).multivariate_normal(coef, cov, 20000)
pos = -smp[:, 1] / (2 * smp[:, 0]); Cos = np.array([np.polyval(s, q) for s, q in zip(smp, pos)])
cov15 = cov * (1.5 / rms) ** 2; smp2 = np.random.default_rng(1).multivariate_normal(coef, cov15, 20000)
pos2 = -smp2[:, 1] / (2 * smp2[:, 0])
out = dict(n=int(len(x)), phi=x.tolist(), C=y.tolist(), a=a, b=b, c=c, cov=cov.tolist(), rms_residual=rms, R2=1 - (res ** 2).sum() / ((y - y.mean()) ** 2).sum(),
           phi_opt=po, phi_opt_sd=float(pos.std()), C_opt=Co, C_opt_sd=float(Cos.std()), phi_opt_sd_sigma1p5=float(pos2.std()),
           residuals=res.tolist())
json.dump(out, open(H / 'cstar_fit.json', 'w'), indent=1, default=float)
fig, ax = plt.subplots(figsize=(W1, 6.0 * CM)); fig.subplots_adjust(left=0.15, right=0.97, bottom=0.17, top=0.95)
xx = np.linspace(0.12, 0.45, 200)
ax.plot(xx, np.polyval(coef, xx), color='0.35', lw=1.0, zorder=1, label=f'parabola, $\\varphi$ 0.15–0.40')
ax.plot(ph[m], Cs[m], 'o', ms=4, color=C['ideal'], zorder=3, label='fitted')
ax.plot(ph[~m], Cs[~m], 'o', ms=4, mfc='w', mec=C['ideal'], zorder=3, label='not fitted')
ax.errorbar(po, Co, xerr=pos.std(), fmt='none', ecolor='k', elinewidth=0.8, capsize=2)
ax.annotate(f'$\\varphi_\\mathrm{{opt}}$ = {po:.3f} ± {pos.std():.3f}\nC* = {Co:.1f} ± {Cos.std():.1f}', (po, Co), xytext=(0.43, 0.13),
            textcoords='axes fraction', fontsize=5.6, arrowprops=dict(arrowstyle='-', lw=0.5, color='0.4'))
ax.set_xlabel('Volume fraction $\\varphi$'); ax.set_ylabel('Chroma C*'); ax.set_xlim(0.12, 0.63); ax.legend(fontsize=5.4, loc='upper right')
fig.savefig(H / 'cstar_fit.png', dpi=300); fig.savefig(H / 'cstar_fit.pdf')
print(f"C* = {a:.1f} + {b:.1f} phi {c:+.1f} phi^2  (n {len(x)}, dof {dof}, rms residual {rms:.2f}, R2 {out['R2']:.3f})")
print('param sd:', np.sqrt(np.diag(cov)).round(1))
print(f"optimum phi {po:.3f} +- {pos.std():.3f} (fit scatter) / +- {pos2.std():.3f} (sigma 1.5 per point); C*max {Co:.1f} +- {Cos.std():.1f}")
print('residuals', dict(zip(x.round(3), res.round(2))))
