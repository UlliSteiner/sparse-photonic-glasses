"""Offline size optimisation of the absorber-doped phi 0.45 lock (green CdS, red CdSSe, red PR 254).
R(lam; d) = R0(y) * exp(-sqrt(4 pi k(lam)/lam * Lp(d))),  y = lam / (n_eff(lam) d),
R0(y): lossless PS lock spectra (Tidy3D, pol. avg.) at d 194 (4 realisations) and d 240 (green control), merged in y;
n_eff: Maxwell-Garnett of the doped spheres at the slab PS fraction; Lp = Lp_fit * d / d_fit (fits from the joins).
Below the measured y range R0 is held at its edge value (the absorber dominates there). Calibrated against FDTD."""
_ROOT = str(__import__('pathlib').Path(__file__).resolve().parents[3])  # repository root
import sys, json, numpy as np
sys.path.insert(0, _ROOT + '/tools'); sys.path.insert(0, _ROOT + '/amorphous/paper_figs_v2')
import cdsse, pr254, lutein
from style import colour
T = _ROOT + '/amorphous/optics/tidy3d/'; PHI = 0.4157
def mg(n):  e = n ** 2; return np.sqrt((e + 2 + 2 * PHI * (e - 1)) / (e + 2 - PHI * (e - 1)))
nPS = lambda L: np.sqrt(cdsse.eps_ps(L))
def pol(s):
    d = [np.genfromtxt(T + f'{s}_{p}_RT.csv', delimiter=',', names=True) for p in 'xy']; L = d[0]['wavelength_um']; o = np.argsort(L)
    return L[o], ((d[0]['R'] + d[1]['R']) / 2)[o]
ys, Rs = [], []
for s, d in [('feas_lock045_rp30_n3_q40_194air_s20', 194.0)] + [(f'p45_lock_s{i}', 194.0) for i in (2, 3, 4)] + [('p45green_noabs', 210 * 1.1423)]:
    L, R = pol(s); ys.append(L * 1000 / (mg(nPS(L)) * d)); Rs.append(R)
yg = np.linspace(min(y.min() for y in ys), max(y.max() for y in ys), 600)
acc = np.zeros_like(yg); cnt = np.zeros_like(yg)
for y, R in zip(ys, Rs):
    m = (yg >= y.min()) & (yg <= y.max()); acc[m] += np.interp(yg[m], y, R); cnt[m] += 1
R0y = acc / np.maximum(cnt, 1)
R0y = np.convolve(R0y, np.ones(9) / 9, 'same'); R0y[:5] = R0y[5]; R0y[-5:] = R0y[-6]
CASES = dict(
    green_CdS=dict(nk=lambda L: cdsse.nk(L, 0.0, 0.15), Lp=5.15, dfit=232.6),
    red_CdSSe=dict(nk=lambda L: cdsse.nk(L, 0.3, 0.15), Lp=7.1, dfit=265.2),
    red_PR254=dict(nk=lambda L: pr254.nk_sphere(L, 0.05, tail='scat'), Lp=5.7, dfit=270.2),  # headline: non-absorbing red tail
    green_lutein=dict(nk=lambda L, _c={}: _c.setdefault('nk', lutein.nk_sphere(L, 2.0)), Lp=5.45, dfit=240 / 0.9783505738683649))  # film d 240 nm
L = np.linspace(0.38, 0.82, 441)
def predict(case, d):
    c = CASES[case]; n, k = c['nk'](L); y = L * 1000 / (mg(n) * d)
    R = np.interp(y, yg, R0y) * np.exp(-np.sqrt(4 * np.pi * k / L * c['Lp'] * d / c['dfit'])); return L * 1000, R
if __name__ == '__main__':
    out = {}
    for case, c in CASES.items():
        q = colour(*predict(case, c['dfit'])); print(f"{case}: offline at FDTD size d {c['dfit']:.0f}: C* {q['C']:.1f} h {q['h']:.0f}")
        rows = []
        for d in np.arange(200, 341, 5.0):
            w, R = predict(case, d); q = colour(w, R); rows.append((d, q['C'], q['h'], q['L'], w[np.argmax(R)]))
        b = max(rows, key=lambda r: r[1]); out[case] = dict(rows=rows, best=b)
        print('   ' + ' '.join(f'{r[0]:.0f}:{r[1]:.0f}/{r[2]:.0f}' for r in rows[::2]))
        print(f'   best d {b[0]:.0f}: C* {b[1]:.1f} h {b[2]:.0f} L* {b[3]:.0f} peak {b[4]:.0f}')
    json.dump(out, open('offline_size.json', 'w'), indent=0, default=float)
