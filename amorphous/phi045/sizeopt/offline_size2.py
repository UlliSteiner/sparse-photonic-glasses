"""offline_size.py + surface reflection of the absorbing spheres: Delta(lam) = (R_FDTD - R_offline) at the FDTD size,
weighted by the absorbed fraction A = 1 - exp(-sqrt(alpha Lp)), added unchanged at other sizes (it depends on lam, not d).
Scan d with hue windows: green 105-150 deg, red hue <= 30 deg (or >= 350)."""
_ROOT = str(__import__('pathlib').Path(__file__).resolve().parents[3])  # repository root
import json, numpy as np
from offline_size import predict, CASES, L, colour
O = _ROOT + '/amorphous/optics/'
F = dict(green_CdS='p45green_CdS_joined_polavg.csv', red_CdSSe='p45red_CdSSe_joined_polavg.csv', red_PR254='p45red_PR254_joined_polavg.csv',
         green_lutein='p45green_lut2_joined_polavg.csv')
def corr(case):
    d = np.genfromtxt(O + F[case], delimiter=',', names=True); w, R = predict(case, CASES[case]['dfit'])
    Rf = np.interp(w, d['wavelength_nm'], d['R_tail_scat' if 'R_tail_scat' in d.dtype.names else d.dtype.names[1]]); c = CASES[case]; n, k = c['nk'](L)
    A = 1 - np.exp(-np.sqrt(4 * np.pi * k / L * c['Lp'])); return np.clip(Rf - R, 0, None) * A
out = {}
for case in CASES:
    D = corr(case); ok = (lambda h: 105 <= h <= 150) if case.startswith('green') else (lambda h: h <= 30 or h >= 350)
    rows = []
    for d in np.arange(200, 341, 5.0):
        w, R = predict(case, d); q = colour(w, R + D); rows.append((d, q['C'], q['h'], q['L'], float(w[np.argmax(R + D)])))
    r0 = [r for r in rows if abs(r[0] - CASES[case]['dfit']) < 3]
    w, R = predict(case, CASES[case]['dfit']); q = colour(w, R + D)
    good = [r for r in rows if ok(r[2])]; b = max(good, key=lambda r: r[1])
    print(f"{case}: calib at d {CASES[case]['dfit']:.0f} C* {q['C']:.1f} h {q['h']:.0f}")
    print('   ' + ' '.join(f'{r[0]:.0f}:{r[1]:.0f}/{r[2]:.0f}' for r in rows[:22]))
    print(f'   best within hue window: d {b[0]:.0f}: C* {b[1]:.1f} h {b[2]:.0f} L* {b[3]:.0f} peak {b[4]:.0f}')
    out[case] = dict(rows=rows, best=b, calib=(CASES[case]['dfit'], q['C'], q['h']))   # model at the FDTD size
json.dump(out, open('offline_size2.json', 'w'), indent=0, default=float)
