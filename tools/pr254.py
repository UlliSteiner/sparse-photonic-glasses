"""Pigment Red 254 (DPP) as absorber in the PS spheres. Spectral shape from the colour-filter transmittance in
Jeong et al., Eurasian ChemTech J. 11, 193 (2009), Fig. 1 (red curve; digitised in media/nk/pr254_digitised.csv,
points hidden under the black curve filled by eye: T ~ 0 from 440 to 572 nm, T(400) ~ 22 %).
Film thickness / pigment content not given -> absolute scale is a parameter: k_band = k in the absorbing band.
k(lam) = k_band * min(1, OD(lam)/OD_BAND), OD = -log10 T; OD_BAND (saturated, >= 2) is a parameter (default 3).
tail='abs': the 600-650 nm deficit (T 0.87-0.97) is absorption (pessimistic), described beyond 604 nm by one
exponential with the decay length fitted to the 604-642 nm points; tail='scat': it is pigment scattering (the 590-600 nm edge continued
exponentially); tail='chsos': red side from the Kubelka-Munk analysis of the CHSOS Pigments Checker
reflectance of Kremer 23180 (work/amorphous/pr254_exp/chsos/), decay 9.5 nm (21 Dec 2026)."""
import numpy as np
from pathlib import Path
_P = np.genfromtxt(Path(__file__).parent / 'media/nk/pr254_digitised.csv', delimiter=',', names=True)
_m = (_P['lam_nm'] < 440) | (_P['lam_nm'] > 572)        # drop dots inside the saturated band (overlap artefacts)
_L = np.r_[400, _P['lam_nm'][_m], 700]; _T = np.r_[22.0, _P['T_pct'][_m], 99.0] / 100
_fill = np.array([[425, 0.04], [432, 0.015], [440, 0.006], [450, 0.0], [560, 0.0], [572, 0.004]])
_L = np.r_[_L, _fill[:, 0]]; _T = np.r_[_T, _fill[:, 1]]; _o = np.argsort(_L); _L, _T = _L[_o], np.clip(_T[_o], 1e-6, 1.0)
_tm = (_P['lam_nm'] >= 604) & (_P['lam_nm'] <= 642)
_TAIL_END = 604.2
_tail_fit = np.polyfit(_P['lam_nm'][_tm], np.log(-np.log10(_P['T_pct'][_tm] / 100)), 1)
_C = np.genfromtxt(Path(__file__).parent / 'media/nk/pr254_chsos_km_shape.csv', delimiter=',', names=True, skip_header=1)
_cm = _C['lam_nm'] >= 615; _C_DECAY = -1 / np.polyfit(_C['lam_nm'][_cm], np.log(_C['ks_rel'][_cm]), 1)[0]
_TAIL_LEN = -1 / _tail_fit[0]; _OD_END = -np.log10(0.870)          # OD of the 604.2 nm point
def OD(lam_nm, tail='abs'):
    od = -np.log10(np.interp(lam_nm, _L, _T))
    if tail == 'abs':
        # beyond 604 nm one exponential, starting at the 604.2 nm point with the decay length fitted to the 604-642 nm
        # points (the 672.7 nm point reads T > 100 %): no kinks, no dip, no floor
        od = np.where(lam_nm > _TAIL_END, _OD_END * np.exp(-(lam_nm - _TAIL_END) / _TAIL_LEN), od)
    if tail == 'scat':
        # edge continued as the 590-600 nm exponential decay instead of the plateau deficit
        od600 = -np.log10(np.interp(600, _L, _T)); od594 = -np.log10(np.interp(594, _L, _T))
        sl = np.log(od600 / od594) / 6.0
        od = np.where(lam_nm > 600, od600 * np.exp(sl * (lam_nm - 600)), od)
    if tail == 'chsos':
        # red side from the CHSOS Pigments Checker reflectance of Kremer 23180 (Kubelka-Munk, media/nk/pr254_chsos_km_shape.csv):
        # OD(lam > 600) = OD_Jeong(600) * KS_rel(lam); beyond 650 nm exponential with the fitted decay (9.5 nm)
        od600 = -np.log10(np.interp(600, _L, _T))
        rel = np.where(lam_nm <= 650, np.interp(lam_nm, _C['lam_nm'], _C['ks_rel']),
                       _C['ks_rel'][-1] * np.exp(-(np.asarray(lam_nm, float) - 650) / _C_DECAY))
        od = np.where(lam_nm > 600, od600 * rel, od)
    return od
def k(lam_um, k_band, od_band=3.0, tail='abs'):
    return k_band * np.minimum(1.0, OD(np.asarray(lam_um) * 1000, tail) / od_band)
if __name__ == '__main__':
    L = np.array([400, 420, 450, 500, 570, 580, 590, 600, 610, 620, 640, 660])
    for t in ('abs', 'scat', 'chsos'):
        print(t, ' '.join(f'{l}:{v:.3g}' for l, v in zip(L, k(L / 1000, 1.0, 3.0, t))))

# ---- sphere material for FDTD: PS + PR 254 absorption (k_band) + Kramers-Kronig index change of that absorption ----
def nk_sphere(lam_um, k_band=0.05, od_band=3.0, tail='abs'):
    """n,k of PR-254-loaded PS. The pigment's own background index (n ~ 2) is NOT included, only the KK change of the
    visible absorption; below 400 nm k is held at k(400) down to 300 nm, zero beyond."""
    lam_um = np.atleast_1d(lam_um)
    def kE(E):
        Lg = 1.23984 / E
        vis = k(np.clip(Lg, 0.40, 0.70), k_band, od_band, tail)
        red = k(0.70, k_band, od_band, tail) * np.exp(-(np.clip(Lg, 0.70, None) - 0.70) / 0.02)
        uv = np.where(Lg >= 0.30, k(0.40, k_band, od_band, tail), 0.0)
        return np.where(Lg > 0.70, red, np.where(Lg >= 0.40, vis, uv))
    h = 1e-3; dn = []
    for e in 1.23984 / lam_um:
        # principal value: symmetric grid with e exactly half-way between nodes
        j = np.arange(-int((e - 0.3) / h), int((8.0 - e) / h)) + 0.5
        E = e + j * h; E = E[E > 0.05]
        dn.append(2 / np.pi * np.sum(E * kE(E) / (E ** 2 - e ** 2)) * h)
    kk = kE(1.23984 / lam_um)
    nPS = np.sqrt(1 + 1.4435 * lam_um ** 2 / (lam_um ** 2 - 0.020216))
    return nPS + np.array(dn), kk
