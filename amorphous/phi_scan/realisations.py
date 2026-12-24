#!/usr/bin/env python
"""C* over independent realisations (seed 1 + seeds 2-4) for phi 0.25-0.40, Tidy3D Fig. 5 set-up; mean +- s.d. and
s.e.m. per phi; parabola fit for phi 0.15-0.40 to the realisation means (weighted by s.e.m.; phi 0.15 and 0.20 have one
realisation, given sigma = the mean single-realisation s.d. of the others). Writes realisations.json, realisations.png/pdf."""
import json, sys
from pathlib import Path
import numpy as np
H = Path(__file__).parent; sys.path.insert(0, str(H.parent / 'paper_figs_v2'))
from style import plt, CM, W1, C, colour, OPT
def C_of(tag):
    d = [np.genfromtxt(OPT + f'tidy3d/phiscan{tag}_194air_s20_{q}_RT.csv', delimiter=',', names=True) for q in 'xy']
    w = d[0]['wavelength_um'] * 1000; c = colour(w, (d[0]['R'] + d[1]['R']) / 2); return float(c['C']), float(c['h'])
out = {}
for p in ('0.15', '0.20', '0.25', '0.30', '0.35', '0.385', '0.40', '0.45', '0.50', '0.55', '0.60'):
    tags = [p] + ([f'{p}s{s}' for s in (2, 3, 4)] if p in ('0.25', '0.30', '0.35', '0.385', '0.40') else [])
    v = [C_of(t) for t in tags if Path(OPT + f'tidy3d/phiscan{t}_194air_s20_y_RT.csv').exists()]
    Cs = np.array([a for a, _ in v]); hs = np.array([b for _, b in v])
    out[p] = dict(C=Cs.tolist(), hue=hs.tolist(), n=len(Cs), mean=float(Cs.mean()), sd=float(Cs.std(ddof=1)) if len(Cs) > 1 else None,
                  sem=float(Cs.std(ddof=1) / np.sqrt(len(Cs))) if len(Cs) > 1 else None, hue_mean=float(hs.mean()))
sd1 = np.mean([o['sd'] for o in out.values() if o['sd'] is not None])
ph = np.array([float(p) for p in out]); mu = np.array([o['mean'] for o in out.values()])
se = np.array([o['sem'] if o['sem'] is not None else sd1 for o in out.values()])
m = ph <= 0.40 + 1e-9
coef, cov = np.polyfit(ph[m], mu[m], 2, w=1 / se[m], cov='unscaled')
chi2 = float((((mu[m] - np.polyval(coef, ph[m])) / se[m]) ** 2).sum()); dof = int(m.sum() - 3)
smp = np.random.default_rng(0).multivariate_normal(coef, cov, 20000); pos = -smp[:, 1] / (2 * smp[:, 0])
po = -coef[1] / (2 * coef[0]); Co = float(np.polyval(coef, po)); Cos = np.array([np.polyval(s, q) for s, q in zip(smp, pos)])
fit = dict(coef_c_b_a=coef.tolist(), cov=cov.tolist(), chi2=chi2, dof=dof, phi_opt=po, phi_opt_sd=float(pos.std()), C_opt=Co,
           C_opt_sd=float(Cos.std()), sd_single_realisation=float(sd1))
json.dump(dict(points=out, fit=fit), open(H / 'realisations.json', 'w'), indent=1, default=float)
fig, ax = plt.subplots(figsize=(W1, 6.0 * CM)); fig.subplots_adjust(left=0.15, right=0.97, bottom=0.17, top=0.95)
for p, o in out.items():
    ax.plot([float(p)] * o['n'], o['C'], '.', ms=3, color='0.6', zorder=2)
ax.errorbar(ph, mu, yerr=[o['sd'] or 0 for o in out.values()], fmt='o', ms=4, color=C['ideal'], mfc=C['ideal'], elinewidth=0.8, capsize=2, zorder=3,
            label='mean ± s.d. of realisations')
xx = np.linspace(0.12, 0.45, 200); ax.plot(xx, np.polyval(coef, xx), color='0.35', lw=1.0, zorder=1, label='parabola, $\\varphi$ 0.15–0.40')
ax.errorbar(po, Co, xerr=pos.std(), fmt='none', ecolor='k', elinewidth=0.8, capsize=2)
ax.text(0.43, 0.10, f'$\\varphi_\\mathrm{{opt}}$ = {po:.3f} ± {pos.std():.3f}\nC* = {Co:.1f} ± {Cos.std():.1f}', transform=ax.transAxes, fontsize=5.6)
ax.plot([], [], '.', color='0.6', label='single realisations')
ax.set_xlabel('Volume fraction $\\varphi$'); ax.set_ylabel('Chroma C*'); ax.set_xlim(0.12, 0.63); ax.legend(fontsize=5.2, loc='upper right')
fig.savefig(H / 'realisations.png', dpi=300); fig.savefig(H / 'realisations.pdf')
for p, o in out.items(): print(p, 'n', o['n'], 'C*', np.round(o['C'], 1), 'mean %.1f' % o['mean'], 'sd', None if o['sd'] is None else round(o['sd'], 2), 'hue %.0f' % o['hue_mean'])
print(f"fit: phi_opt {po:.3f} +- {pos.std():.3f}, C*max {Co:.1f} +- {Cos.std():.1f}, chi2 {chi2:.1f} / dof {dof}, single-realisation sd {sd1:.2f}")
