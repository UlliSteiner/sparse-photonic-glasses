"""Join split Tidy3D runs of absorbing red films into one spectrum (SI, "Split runs").

A sharp absorption edge cannot be fitted by passive poles without spurious loss, so each film is run twice:
  - an absorbing run below the edge (medium with the full k);
  - a lossless run above the edge (medium with the absorber's Kramers-Kronig index change, k ~ 0).
The weak red-side absorption is added to the lossless run with the diffusive absorption law
    R = R_lossless * exp(-sqrt(alpha * Lp)),   alpha = 4 pi k / lambda,
with Lp fitted in the overlap of the two runs (5-point running mean of R). Below the join wavelength the absorbing run
is used, above it the corrected lossless run. x and y are averaged on a 1 nm grid.

Usage (tidy3d env, for the PR 254 pole-tail correction):
    python join_split_runs.py cdsse  OPTICS_DIR   -> OPTICS_DIR/red265_CdSSe_joined_polavg.csv
    python join_split_runs.py pr254  OPTICS_DIR   -> OPTICS_DIR/red270_PR254_joined_polavg.csv
OPTICS_DIR contains tidy3d/<run>_{x,y}_RT.csv.
"""
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))


def rd(f):
    d = np.genfromtxt(f, delimiter=',', names=True)
    return d[np.argsort(d['wavelength_um'])]


def smooth(x):
    return np.convolve(x, np.ones(5) / 5, 'same')


def fit_lp(ov, R_abs_run, R_lossless_run, k_ov):
    """Path length Lp (um) that maps the lossless run onto the absorbing run in the overlap ov (um)."""
    a = 4 * np.pi * k_ov / ov
    r = minimize_scalar(lambda Lp: np.sum((R_lossless_run * np.exp(-np.sqrt(a * Lp)) - R_abs_run) ** 2),
                        bounds=(0.1, 500), method='bounded')
    return r.x, np.sqrt(r.fun / len(ov))


def join(b, l, k_of_wl, ov, w_join):
    wl = l['wavelength_um']
    Lp, rms = fit_lp(ov, np.interp(ov, b['wavelength_um'], smooth(b['R'])), np.interp(ov, wl, smooth(l['R'])), k_of_wl(ov))
    Rc = l['R'] * np.exp(-np.sqrt(4 * np.pi * k_of_wl(wl) / wl * Lp))
    mb, ml = b['wavelength_um'] < w_join, wl >= w_join
    return np.r_[b['wavelength_um'][mb], wl[ml]] * 1000, np.r_[b['R'][mb], Rc[ml]], Lp, rms


def cdsse_film(odir, pre='red265_CdSSe'):
    import cdsse
    k = lambda w: cdsse.nk(w, 0.3, 0.15)[1]
    g = np.arange(400, 800.1, 1.0); Rs = []
    for p in 'xy':
        b = rd(odir / f'tidy3d/{pre}_blue575_{p}_RT.csv'); l = rd(odir / f'tidy3d/{pre}_lossless540_{p}_RT.csv')
        w, R, Lp, rms = join(b, l, k, np.linspace(0.545, 0.585, 30), 0.56)
        print(f'CdSSe {p}: Lp {Lp:.1f} um (rms {rms:.4f})'); Rs.append(np.interp(g, w, R))
    out = odir / f'{pre}_joined_polavg.csv'
    np.savetxt(out, np.c_[g, np.mean(Rs, 0)], delimiter=',', header='wavelength_nm,R_polavg', comments='')
    return out


def cds_green_film(odir, pre=None):
    """Green glass: phi 0.45 lock, CdS 15 vol% (tools/cdsse.py, x = 0), d 233 nm. The absorbing run has spurious loss
    above ~520 nm (abs/lossless levels off at ~0.6 where real CdS k < 1e-4), so join at 515 nm with Lp fitted on
    500-515 nm, where the real CdS absorption dominates (Lp 5-6 um there; C* 58.6-61.5 for Lp 4-10 um)."""
    import cdsse
    k = lambda w: cdsse.nk(w, 0.0, 0.15)[1]
    g = np.arange(400, 800.1, 1.0); Rs = []
    for p in 'xy':
        b = rd(odir / f'tidy3d/p45green_CdS_abs580_{p}_RT.csv'); l = rd(odir / f'tidy3d/p45green_CdS_lossless500_{p}_RT.csv')
        w, R, Lp, rms = join(b, l, k, np.linspace(0.50, 0.515, 15), 0.515)
        print(f'CdS green {p}: Lp {Lp:.1f} um (rms {rms:.4f})'); Rs.append(np.interp(g, w, R))
    out = odir / 'p45green_CdS_joined_polavg.csv'
    np.savetxt(out, np.c_[g, np.mean(Rs, 0)], delimiter=',', header='wavelength_nm,R_polavg', comments='')
    return out


def pr254_film(odir, pre='red270_PR254'):
    import pr254 as P, tidy3d as td
    spur = td.Lorentz.from_file(str(HERE / 'media/PS_PR254_k0.05_lossless575.json'))   # lossless medium's own pole-tail k
    g = np.arange(400, 800.1, 1.0); res = {'abs': [], 'scat': []}
    for p in 'xy':
        a = rd(odir / f'tidy3d/{pre}_abs590_{p}_RT.csv'); l = rd(odir / f'tidy3d/{pre}_lossless575_{p}_RT.csv')
        wl = l['wavelength_um']; ks = spur.nk_model(td.C_0 / wl)[1]
        ks_of = lambda w: np.interp(w, wl, ks)
        ov = np.linspace(0.577, 0.588, 12)
        Lp, rms = fit_lp(ov, np.interp(ov, a['wavelength_um'], smooth(a['R'])), np.interp(ov, wl, smooth(l['R'])),
                         np.clip(P.k(ov, 0.05) - ks_of(ov), 0, None))
        print(f'PR254 {p}: Lp {Lp:.1f} um (rms {rms:.4f})')
        for tail in res:
            k_eff = np.clip(P.k(wl, 0.05, 3.0, tail) - ks, 0, None)
            Rc = l['R'] * np.exp(-np.sqrt(4 * np.pi * k_eff / wl * Lp))
            m, ml = a['wavelength_um'] < 0.58, wl >= 0.58
            res[tail].append(np.interp(g, np.r_[a['wavelength_um'][m], wl[ml]] * 1000, np.r_[a['R'][m], Rc[ml]]))
    out = odir / f'{pre}_joined_polavg.csv'
    np.savetxt(out, np.c_[g, np.mean(res['abs'], 0), np.mean(res['scat'], 0)], delimiter=',',
               header='wavelength_nm,R_tail_abs,R_tail_scat', comments='')
    return out


def lutein_green_film(odir, pre='p45green_lut2'):
    """Green glass with lutein (2 wt% in PS, olive-oil spectrum, tools/lutein.py), d 245 nm. As for CdS, the absorbing
    run shows spurious loss above ~515 nm (1-R-T = 0.37-0.39 at 550-560 nm where the fitted k < 4e-5; same 0.35-0.39 in
    the CdS run), so join at 510 nm with Lp fitted on 495-510 nm, where lutein absorption dominates (k 0.03-0.005).
    Lp = 5.4-5.5 um, as in the offline calibration (5.15 um x 245/232.6). C* 66.8-68.6 for windows 490-515 nm."""
    import lutein
    k = lambda w: lutein.nk_sphere(w, 2.0)[1]
    g = np.arange(400, 800.1, 1.0); Rs = []
    for p in 'xy':
        fb, fl = odir / f'tidy3d/{pre}_abs560_{p}_RT.csv', odir / f'tidy3d/{pre}_lossless500_{p}_RT.csv'
        if not (fb.exists() and fl.exists()): continue
        w, R, Lp, rms = join(rd(fb), rd(fl), k, np.linspace(0.495, 0.51, 15), 0.51)
        print(f'lutein green {p}: Lp {Lp:.1f} um (rms {rms:.4f})'); Rs.append(np.interp(g, w, R))
    out = odir / f'{pre}_joined_polavg.csv'
    np.savetxt(out, np.c_[g, np.mean(Rs, 0)], delimiter=',', header='wavelength_nm,R_polavg', comments='')
    return out


if __name__ == '__main__':
    which, odir = sys.argv[1], Path(sys.argv[2]); pre = sys.argv[3:]   # optional run prefix, e.g. p45red_CdSSe
    print('wrote', {'cdsse': cdsse_film, 'pr254': pr254_film, 'cds_green': cds_green_film, 'lutein_green': lutein_green_film}[which](odir, *pre))
