"""Lutein in polystyrene. Specific absorption coefficient a(lambda) in cm^-1 (mg/ml)^-1 (decadic), 380-520 nm, 5 nm,
from Zscheile et al., Plant Physiol. 17, 331 (1942), as tabulated by the Natural Phenomena Simulation Group, Waterloo
(media/nk/lutein_zscheile1942_specific_abs.txt; peak 254 at 445 nm = 1.45e5 M^-1 cm^-1, consistent with Craft & Soares 1992).
Solution spectrum. Beyond 520 nm: exponential tail fitted to 505-520 nm. shift_nm: rigid red shift for the solid
(LB films show the long-wavelength band at ~504 nm, ~5-10 nm red of solution). k = ln(10) a c lambda / (4 pi),
c (mg/ml) = wt% * 10 * rho(PS 1.05)."""
import numpy as np
from pathlib import Path
_D = np.loadtxt(Path(__file__).parent / 'media/nk/lutein_zscheile1942_specific_abs.txt')
_t = _D[(_D[:, 0] >= 505) & (_D[:, 0] <= 520)]; _b, _a = np.polyfit(_t[:, 0], np.log(_t[:, 1]), 1)   # ln a = _a + _b*lam
def spec_abs(lam_nm, shift_nm=0.0):
    l = np.asarray(lam_nm, float) - shift_nm
    return np.where(l <= 520, np.interp(l, _D[:, 0], _D[:, 1]), np.exp(_a + _b * l))
# Olive-oil spectrum (Bernstein et al. 2010, Fig. 2), normalised; scaled to the Zscheile peak (254 cm^-1 (mg/ml)^-1).
# Olive oil (n ~ 1.47) is closer to a polymer matrix than Zscheile's solvent: peaks 455/484 nm vs 445/474 nm.
_B = np.genfromtxt(Path(__file__).parent / 'media/nk/lutein_bernstein2010_oliveoil_norm.csv', delimiter=',', names=True, skip_header=3)
def spec_abs_oil(lam_nm, shift_nm=0.0):
    l = np.asarray(lam_nm, float) - shift_nm
    return np.interp(l, _B['lam_nm'], _B['A'], left=_B['A'][0], right=0.0) * float(_D[:, 1].max())
def k(lam_um, wt_pct, shift_nm=0.0, rho=1.05, source='zscheile'):
    c = wt_pct * 10 * rho
    sa = spec_abs_oil if source == 'oil' else spec_abs
    alpha = np.log(10) * sa(lam_um * 1000, shift_nm) * c
    return alpha * 1e-4 * lam_um / (4 * np.pi)
if __name__ == '__main__':
    print('tail decay length %.1f nm' % (-1 / _b))
    for l in (0.445, 0.48, 0.50, 0.52, 0.54, 0.56): print(l, 'k per wt%% %.2e' % k(l, 1), ' +8 nm shift %.2e' % k(l, 1, 8))

# ---- sphere material for FDTD: PS + lutein absorption (olive-oil spectrum) + Kramers-Kronig index change ----
def nk_sphere(lam_um, wt_pct=2.0, source='oil'):
    """n,k of lutein-loaded PS. Only the KK change of the lutein absorption is added to PS (Sellmeier); below the
    digitised range (392 nm) k is held at k(392 nm) down to 330 nm, zero beyond (crude UV, affects n by < 0.002)."""
    lam_um = np.atleast_1d(np.asarray(lam_um, float))
    k392 = float(k(0.392, wt_pct, source=source))
    def kE(E):
        Lg = 1.23984 / E
        return np.where(Lg >= 0.392, k(np.clip(Lg, 0.392, 2.0), wt_pct, source=source), np.where(Lg >= 0.33, k392, 0.0))
    h = 1e-3; dn = []
    for e in 1.23984 / lam_um:
        j = np.arange(-int((e - 0.3) / h), int((8.0 - e) / h)) + 0.5
        E = e + j * h; E = E[E > 0.05]
        dn.append(2 / np.pi * np.sum(E * kE(E) / (E ** 2 - e ** 2)) * h)
    nPS = np.sqrt(1 + 1.4435 * lam_um ** 2 / (lam_um ** 2 - 0.020216))
    return nPS + np.array(dn), kE(1.23984 / lam_um)
