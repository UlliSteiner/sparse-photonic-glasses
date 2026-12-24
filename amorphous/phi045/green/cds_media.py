"""CdS nanocrystals (15 vol%, Maxwell-Garnett in PS; tools/cdsse.py with x = 0, Treharne n,k) for a green glass.
Split like the red CdSSe glass: blue520 = absorbing run 400-580 nm (5-pole fit, FastDispersionFitter);
lossless500 = PS + lossless Lorentz poles fitted to n over 500-800 nm. Writes tools/media/PS_CdS_f0.15_{abs580_p5,lossless500}.json"""
_ROOT = str(__import__('pathlib').Path(__file__).resolve().parents[3])  # repository root
import sys, numpy as np, tidy3d as td
from tidy3d.plugins.dispersion import FastDispersionFitter, AdvancedFastFitterParam
from scipy.optimize import least_squares
sys.path.insert(0, _ROOT + '/tools'); import cdsse
C = td.C_0; fPS = C / np.sqrt(0.020216); F = 0.15; M = _ROOT + '/tools/media/'
La = np.linspace(0.40, 0.58, 200); n, k = cdsse.nk(La, 0.0, F)
fit = FastDispersionFitter(wvl_um=La, n_data=n, k_data=k)
mabs, rms = fit.fit(min_num_poles=5, max_num_poles=5, tolerance_rms=1e-4)
mabs = mabs.updated_copy(name='PS_CdS_f0.15_abs580_p5'); nf, kf = mabs.nk_model(C / La)
print('abs580: rms %.2g, max|dn| %.4f, max|dk| %.4f' % (rms, np.abs(nf - n).max(), np.abs(kf - k).max()))
print('  ' + ' '.join(f'{l*1000:.0f}:{a:.4f}/{b:.4f}' for l, a, b in zip(La[::20], kf[::20], k[::20])))
Ll = np.linspace(0.50, 0.80, 200); nl = cdsse.nk(Ll, 0.0, F)[0]
def one(p): return td.Lorentz(eps_inf=1.0, coeffs=[(1.4435, fPS, 0.0), (p[0], C / p[1], 1e-4 * C / p[1]), (p[2], C / p[3], 0.0)], name='PS_CdS_f0.15_lossless500')
s = least_squares(lambda p: one(p).nk_model(C / Ll)[0] - nl, [0.05, 0.47, 0.2, 0.3], bounds=([0, 0.3, 0, 0.12], [2, 0.49, 2, 0.4]))
ml = one(s.x); nn, kk = ml.nk_model(C / Ll)
print('lossless500: max|dn| %.4f, max k %.2g' % (np.abs(nn - nl).max(), kk.max()))
mabs.to_file(M + 'PS_CdS_f0.15_abs580_p5.json'); ml.to_file(M + 'PS_CdS_f0.15_lossless500.json')
