"""Fig. 2 (revised): optimisation of the packing fraction. Tidy3D, hue-matched sizes (peak ~430 nm), dispersive PS,
2.9 um films, light from air, ideal black backing.
(A) C* vs phi: frozen charged liquid (realisations, mean +- s.d., weighted parabola over 0.25-0.40), partner-locked films
    (best lock per phi), dried use case, MRJ, stealthy packing derived from the phi 0.30 champion.
(B) S_V peak height and S_V at the red backscattering wavevector vs phi (frozen liquid)."""
_ROOT = str(__import__('pathlib').Path(__file__).resolve().parents[2])  # repository root
import json, numpy as np
from style import plt, CM, W2, panel, colour, C, OPT, save
A = _ROOT + '/amorphous/'
R = json.load(open(A + 'phi_scan/realisations.json')); SUM = json.load(open(A + 'phi_scan/summary.json'))
def cstar(stem):
    try:
        d = [np.genfromtxt(OPT + f'tidy3d/{stem}_{q}_RT.csv', delimiter=',', names=True) for q in 'xy']
    except OSError:
        return None
    w = d[0]['wavelength_um'] * 1000; return float(colour(w, (d[0]['R'] + d[1]['R']) / 2)['C'])
def mean_sd(stems):
    v = [c for c in (cstar(s) for s in stems) if c is not None]
    return (np.mean(v), np.std(v, ddof=1) if len(v) > 1 else 0.0, len(v)) if v else (None, None, 0)
fig, axs = plt.subplots(1, 2, figsize=(W2, 6.2 * CM), gridspec_kw=dict(width_ratios=[1.5, 1], wspace=0.3, left=0.07, right=0.98, bottom=0.18, top=0.93))
ax = axs[0]; panel(ax, 'A', x=-0.1)
ph = np.array(sorted(float(p) for p in R['points'])); out = {}
for p in R['points']:
    o = R['points'][p]; x = float(p)
    ax.plot([x] * len(o['C']), o['C'], 'o', ms=2, color=C['ideal30'], alpha=0.35, mec='none')
mu = np.array([R['points'][f'{p:.2f}' if f'{p:.2f}' in R['points'] else f'{p:.3f}']['mean'] for p in ph])
sd = np.array([R['points'][f'{p:.2f}' if f'{p:.2f}' in R['points'] else f'{p:.3f}']['sd'] or 0 for p in ph])
ax.errorbar(ph, mu, yerr=sd, fmt='o-', color=C['ideal30'], ms=3.5, lw=1, capsize=1.5, label='frozen charged liquid')
c, b, a0 = R['fit']['coef_c_b_a']; xx = np.linspace(0.23, 0.42, 50)
ax.plot(xx, c * xx ** 2 + b * xx + a0, color=C['ideal30'], lw=0.6, ls='--')
ax.annotate(f"optimum $\\phi$ = {R['fit']['phi_opt']:.3f} ± {R['fit']['phi_opt_sd']:.3f}\n$C$* = {R['fit']['C_opt']:.1f} ± {R['fit']['C_opt_sd']:.1f}",
            (R['fit']['phi_opt'], R['fit']['C_opt'] + 1.5), xytext=(0.30, 69), fontsize=5.5, color=C['ideal30'], ha='center')
locks = {0.30: ['feas030_lock45q40_194air_s20'], 0.40: ['feas_lock040_rp35_n3_q40_194air_s20'],
         0.45: ['feas_lock045_rp30_n3_q40_194air_s20'] + [f'p45_lock_s{s}' for s in (2, 3, 4)],
         0.50: ['PACSlock194air_s20'] + [f'PACSlock194air_r{s}_s20' for s in (2, 3, 4)]}
lx, ly, le = [], [], []
for x, st in locks.items():
    m, s_, n = mean_sd(st)
    if m is not None: lx.append(x); ly.append(m); le.append(s_); out[f'lock_{x}'] = dict(C=m, sd=s_, n=n)
ax.errorbar(lx, ly, yerr=le, fmt='s-', color=C['lock45'], ms=3.5, lw=1, capsize=1.5, label='Coulomb-arrested (best per $\\phi$)')
for lab, st, mk, col in (('dried, supercritical', 'p45_dry_cap0', 'v', C['lock45']), ('dried, capillary', 'p45_dry_cap20', 'v', '#9ab8e8')):
    v = cstar(st)
    if v is not None: ax.plot(0.45, v, mk, color=col, ms=4, label=lab); out[st] = v
v = cstar('p45_mrj')
if v is not None: ax.plot(0.633, v, 'D', color=C['mrj'], ms=3.5, label='MRJ'); out['mrj'] = v
v = cstar('feas_stealthy_from_s4_chi0.40_194air_s20')
if v is not None: ax.plot(0.30, v, '^', color=C['stealthy30'], ms=4, label='stealthy (from $\\phi$ 0.30 champion)'); out['stealthy30'] = v
ax.axvline(0.45, color=C['lock45'], lw=0.4, ls=':')
ax.set_xlabel('packing fraction $\\phi$'); ax.set_ylabel('chroma $C$*'); ax.set_xlim(0.12, 0.66); ax.set_ylim(15, 72)
ax.legend(fontsize=5, loc='lower right', frameon=False, ncol=2)
ax = axs[1]; panel(ax, 'B', x=-0.2)
ps = sorted(SUM, key=float); x = [float(p) for p in ps]
ax.plot(x, [SUM[p]['peak'] for p in ps], 'o-', color=C['ideal30'], ms=3, lw=1, label='S$_V$ peak height')
ax.set_xlabel('packing fraction $\\phi$'); ax.set_ylabel('S$_V$ peak height', color=C['ideal30']); ax.set_ylim(0, 5)
ax2 = ax.inset_axes([0.42, 0.12, 0.53, 0.45])
def sred(p, lam=700.0):   # S_V at the backscattering wavevector of lam in the film (physical d = 210 x scale x 0.9246)
    d = np.load(A + f'phi_scan/sv_{p}.npz'); kd = 4 * np.pi * SUM[p]['n_eff'] * 210 * SUM[p]['scale'] * 0.9246 / lam
    return float(np.interp(kd, d['kd'], np.convolve(d['S'], np.ones(3) / 3, 'same')))
ax2.semilogy(x, [sred(p) for p in ps], 'o-', color='#c0392b', ms=2.5, lw=0.8)
ax2.set_title('S$_V$ at red backscattering (700 nm, in the film)', fontsize=5); ax2.tick_params(labelsize=4.8, length=1.5, pad=1)
ax2.set_xlim(0.12, 0.62)
save(fig, 'FigS_phi_optimisation')
json.dump(out, open('fig_phi_opt.json', 'w'), indent=1)
print(json.dumps(out, indent=0))
