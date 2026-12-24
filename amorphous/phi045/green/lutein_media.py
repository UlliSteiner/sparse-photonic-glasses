"""Lutein 2 wt% in PS (olive-oil spectrum, tools/lutein.py nk_sphere: KK index change included) for a green glass.
Split like the CdS green glass: abs560 = absorbing run 400-560 nm (pole fit, FastDispersionFitter);
lossless500 = PS + lossless Lorentz poles fitted to n over 500-800 nm.
Writes tools/media/PS_lutein2_{abs560_pN,lossless500}.json"""
_ROOT = str(__import__('pathlib').Path(__file__).resolve().parents[3])  # repository root
import sys, numpy as np, tidy3d as td
from tidy3d.plugins.dispersion import FastDispersionFitter
from scipy.optimize import least_squares
sys.path.insert(0, _ROOT + '/tools'); import lutein
C = td.C_0; fPS = C / np.sqrt(0.020216); M = _ROOT + '/tools/media/'
La = np.linspace(0.40, 0.56, 241); n, k = lutein.nk_sphere(La, 2.0)
best = None
for p in (5, 6, 7):
    fit = FastDispersionFitter(wvl_um=La, n_data=n, k_data=k)
    m, rms = fit.fit(min_num_poles=p, max_num_poles=p, tolerance_rms=1e-5)
    nf, kf = m.nk_model(C / La); tail = La > 0.53
    print(f'abs560 p{p}: rms {rms:.2g}, max|dn| {np.abs(nf - n).max():.4f}, max|dk| {np.abs(kf - k).max():.4f}, '
          f'max k beyond 530 nm {kf[tail].max():.2e} (true {k[tail].max():.1e}), min k {kf.min():.1e}')
    score = np.abs(kf - k).max() + kf[tail].max()
    if best is None or score < best[0]: best = (score, p, m)
_, p, m = best; m = m.updated_copy(name=f'PS_lutein2_abs560_p{p}'); m.to_file(M + f'PS_lutein2_abs560_p{p}.json'); print('chose', p)
nf, kf = m.nk_model(C / La)
print('  ' + ' '.join(f'{l*1000:.0f}:{a:.4f}/{b:.4f}' for l, a, b in zip(La[::20], kf[::20], k[::20])))
Ll = np.linspace(0.50, 0.80, 200); nl = lutein.nk_sphere(Ll, 2.0)[0]
def one(q): return td.Lorentz(eps_inf=1.0, coeffs=[(1.4435, fPS, 0.0), (q[0], C / q[1], 1e-4 * C / q[1]), (q[2], C / q[3], 0.0)], name='PS_lutein2_lossless500')
s = least_squares(lambda q: one(q).nk_model(C / Ll)[0] - nl, [0.02, 0.47, 0.05, 0.3], bounds=([0, 0.3, 0, 0.12], [2, 0.495, 2, 0.4]))
ml = one(s.x); nn, kk = ml.nk_model(C / Ll)
print('lossless500: max|dn| %.4f, max k %.2g' % (np.abs(nn - nl).max(), kk.max())); ml.to_file(M + 'PS_lutein2_lossless500.json')
