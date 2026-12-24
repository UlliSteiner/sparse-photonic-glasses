"""Polystyrene doped with a Disperse-Red-1-like dye, as Lorentz poles (passive, Kramers-Kronig consistent).
Target k = kmax * Gaussian in photon energy (centre 2.53 eV = 490 nm, FWHM 0.63 eV ~ 430-560 nm, DR1 in PS/PMMA).
Pole centres on a fixed grid, damping fixed; strengths from non-negative least squares on eps'' = 2 n k.
Writes media/PS_DR1_k<kmax>.json (td.Lorentz incl. the PS Sellmeier pole)."""
import sys, numpy as np, tidy3d as td
from scipy.optimize import nnls
C = td.C_0; fPS = C / np.sqrt(0.020216)
E0, FW = 2.53, 0.63
CENTRES = np.linspace(0.42, 0.60, 6); DAMP = 0.055   # 5 active poles, k within 5 % of kmax; red tail (650 nm) ~50 % stronger than the Gaussian, i.e. slightly pessimistic
def k_target(L, kmax):
    E = 1.23984 / L; return kmax * np.exp(-(E - E0) ** 2 / (2 * (FW / 2.355) ** 2))
def pole_eps2(L, c, de=1.0):
    f = C / L; f0 = C / c; g = DAMP * f0
    eps = de * f0 ** 2 / (f0 ** 2 - 2j * f * g - f ** 2)   # tidy3d Lorentz convention (checked below)
    return eps.imag
def build(kmax):
    L = np.linspace(0.36, 0.90, 400); nPS = np.sqrt(1 + 1.4435 * L ** 2 / (L ** 2 - 0.020216))
    A = np.column_stack([pole_eps2(L, c) for c in CENTRES]); b = 2 * nPS * k_target(L, kmax)
    de, _ = nnls(A, b)
    return td.Lorentz(eps_inf=1.0, coeffs=[(1.4435, fPS, 0.0)] + [(float(d), C / c, DAMP * C / c) for d, c in zip(de, CENTRES) if d > 0],
                      name=f'PS_DR1_k{kmax:g}')
if __name__ == '__main__':
    L = np.linspace(0.38, 0.85, 300)
    for kmax in map(float, sys.argv[1:]):
        m = build(kmax); nn, kk = m.nk_model(C / L); kt = k_target(L, kmax)
        nPS = np.sqrt(1 + 1.4435 * L ** 2 / (L ** 2 - 0.020216))
        print(f'kmax {kmax}: poles {len(m.coeffs)-1}, max|k-target| {np.abs(kk-kt).max():.5f} ({np.abs(kk-kt).max()/kmax*100:.1f}% of kmax), n-nPS at 650 {np.interp(.65,L,nn-nPS):+.4f}')
        print('   ' + ' '.join(f'{l*1000:.0f}:{np.interp(l,L,kk):.4f}' for l in (0.40, 0.44, 0.49, 0.54, 0.58, 0.60, 0.62, 0.65, 0.70)))
        m.to_file(f'media/PS_DR1_k{kmax:g}.json')

# ---- long-pass edge absorber (design target for red glasses; see absorber_design.py) ----
def k_edge(L, kmax, lam_e=0.58, width=0.007):
    return kmax / (1 + np.exp((L - lam_e) / width))
def build_edge(kmax, lam_e=0.58, width=0.007, centres=None, damp=0.03, fit_range=(0.36, 0.90)):
    """Lorentz poles (non-negative strengths, NNLS) on top of PS reproducing k_edge. Returns (medium, max error)."""
    if centres is None:
        centres = np.arange(0.38, lam_e + 0.0001, 0.02)
    L = np.linspace(*fit_range, 600); nPS = np.sqrt(1 + 1.4435 * L ** 2 / (L ** 2 - 0.020216))
    def e2(c, d):
        f = C / L; f0 = C / c; g = d * f0; return (f0 ** 2 / (f0 ** 2 - 2j * f * g - f ** 2)).imag
    cols, meta = [], []
    for c in centres:
        for d in np.atleast_1d(damp):
            cols.append(e2(c, d)); meta.append((c, d))
    w = 1 + 30 * (L > lam_e + 0.02)                 # weight the transparent side: the red tail matters most
    de, _ = nnls(np.column_stack(cols) * w[:, None], 2 * nPS * k_edge(L, kmax, lam_e, width) * w)
    m = td.Lorentz(eps_inf=1.0, coeffs=[(1.4435, fPS, 0.0)] + [(float(x), C / c, d * C / c) for x, (c, d) in zip(de, meta) if x > 1e-9],
                   name=f'PS_edge{lam_e*1000:.0f}_k{kmax:g}')
    return m
