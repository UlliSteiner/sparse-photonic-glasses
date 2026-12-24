"""Green glass (phi 0.45 lock, CdS 15 vol%): absorbing run, lossless run, joined spectrum; control without absorber."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from style import colour, OPT
T = OPT + 'tidy3d/'
def pol(s):
    d = [np.genfromtxt(T + f'{s}_{p}_RT.csv', delimiter=',', names=True) for p in 'xy']; w = d[0]['wavelength_um'] * 1000; o = np.argsort(w)
    return w[o], ((d[0]['R'] + d[1]['R']) / 2)[o]
fig, ax = plt.subplots(figsize=(6, 3.6))
for s, lab, st in (('p45green_noabs', 'no absorber', ':'), ('p45green_CdS_abs580', 'CdS run 400-580', '-'), ('p45green_CdS_lossless500', 'lossless run 500-800 (n with CdS)', '--')):
    w, R = pol(s); ax.plot(w, R, st, lw=1, label=lab)
j = np.genfromtxt(OPT + 'p45green_CdS_joined_polavg.csv', delimiter=',', names=True)
q = colour(j['wavelength_nm'], j['R_polavg']); ax.plot(j['wavelength_nm'], j['R_polavg'], 'k', lw=1.6, label=f"joined: C* {q['C']:.1f}, h {q['h']:.0f}°")
ax.add_patch(plt.Rectangle((700, 0.42), 80, 0.08, color=np.clip(q['rgb'], 0, 1)))
q0 = colour(*pol('p45green_noabs')); ax.add_patch(plt.Rectangle((610, 0.42), 80, 0.08, color=np.clip(q0['rgb'], 0, 1)))
ax.axvline(515, color='0.6', lw=0.5); ax.set_xlabel('wavelength (nm)'); ax.set_ylabel('R (pol. avg.)'); ax.set_xlim(400, 800); ax.set_ylim(0, 0.55)
ax.legend(fontsize=7, loc='upper left'); fig.tight_layout(); fig.savefig('green_check.png', dpi=200); fig.savefig('FigS_green_join.pdf')
