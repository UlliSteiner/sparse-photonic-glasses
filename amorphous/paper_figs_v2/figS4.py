"""Fig. S4  Absorbers of the red glasses (formerly main-text Fig. 6A, C): A extinction coefficient of the sphere
material; B C* of the CdSSe glass against flat PS films with the same amount of CdSSe (transfer matrix, black backing)."""
from style import *
from matplotlib.path import Path
import cdsse, pr254, lutein, absorber_design as AD

fig = plt.figure(figsize=(W2, 6.0 * CM))
gs = fig.add_gridspec(1, 2, width_ratios=[1.5, 1], wspace=0.35, left=0.08, right=0.985, bottom=0.2, top=0.9)
# spectra (for the CdSSe glass C* in B)
def rd(f, col='R'):
    d = np.genfromtxt(OPT + f, delimiter=',', names=True); w = d['wavelength_nm'] if 'wavelength_nm' in d.dtype.names else d['wavelength_um'] * 1000
    o = np.argsort(w); return w[o], d[col][o]
c = np.genfromtxt(OPT + 'p45red_CdSSe_joined_polavg.csv', delimiter=',', names=True); p = np.genfromtxt(OPT + 'red270_PR254_joined_polavg.csv', delimiter=',', names=True)
spec = [('no absorber, $d$ 281 nm', *rd('tidy3d/red281_dye0_s15_x_RT.csv'), C['mrj'], '-'),
        ('DR1, $d$ 281 nm', *rd('tidy3d/red281_dye0.03_s15_x_RT.csv'), C['dr1'], '-'),
        ('CdSSe, $d$ 259 nm', c['wavelength_nm'], c['R_polavg'], C['cdsse'], '-'),
        ('PR 254, $d$ 270 nm', p['wavelength_nm'], p['R_tail_abs'], C['pr254'], '-')]
res = {}
for i, (lab, w, R, col, ls) in enumerate(spec):
    cc = colour(w, R); res[lab] = cc
res = {}
for i, (lab, w, R, col, ls) in enumerate(spec):
    res[lab] = colour(w, R)

# A (formerly Fig. 6A): absorber k spectra (inside the spheres)
ax = fig.add_subplot(gs[0]); panel(ax, 'A', x=-0.1, y=1.06)
lam = np.arange(400, 801, 2.0)
kc = cdsse.nk(lam / 1000, 0.3, 0.15)[1]
kp = pr254.k(lam / 1000, 0.05, 3.0, 'chsos'); kd = AD.gauss_E(lam / 1000, 0.03, 2.53, 0.63)
for k_, lab, col in ((kd, 'DR1 (dye)', C['dr1']), (kc, 'CdS$_\\mathrm{0.7}$Se$_\\mathrm{0.3}$ 15 vol%', C['cdsse'])):
    ax.semilogy(lam, np.clip(k_, 1e-7, None), color=col, lw=1.0, label=lab)
# PR 254: solid where k follows the measured transmittance, dashed where the source data are saturated (k set to k_band)
sat = kp >= 0.05 * (1 - 1e-9); kps = pr254.k(lam / 1000, 0.05, 3.0, 'abs')
i0, i1 = np.flatnonzero(sat)[[0, -1]]
ax.semilogy(lam, np.where(sat, np.nan, kp), color=C['pr254'], lw=1.0, label='PR 254 (pigment)')
ax.semilogy(lam[i0 - 1:i1 + 2], kp[i0 - 1:i1 + 2], color=C['pr254'], lw=1.0, ls=(0, (2, 1.5)))
ax.text(lam[(i0 + i1) // 2], 0.075, 'saturated in data', fontsize=5, color=C['pr254'], ha='center', va='bottom')
kl = lutein.k(lam / 1000, 2.0, source='oil')
ax.semilogy(lam, np.where(kl > 0, kl, np.nan), color='#5f8f1f', lw=1.0, label='lutein 2 wt%')
ax.set_xlim(400, 800); ax.set_ylim(1e-6, 0.2); ax.set_xlabel('Wavelength (nm)'); ax.set_ylabel('Extinction coefficient $k$')
ax.legend(loc='lower left', fontsize=5.3, borderaxespad=0.1)

# B (formerly Fig. 6C): structure vs the same CdSSe in a flat film
ax = fig.add_subplot(gs[1]); panel(ax, 'B', x=-0.3, y=1.06)
lamu = np.arange(0.40, 0.8001, 0.0002)
def incoh(f, d):
    n, k = cdsse.nk(lamu, 0.3, f); N = n + 1j * k; R1 = abs((1 - N) / (1 + N)) ** 2; Ta = np.exp(-4 * np.pi * k * d / lamu)
    return R1 + (1 - R1) ** 2 * R1 * Ta ** 2 / (1 - R1 ** 2 * Ta ** 2)
# phi 0.45 Coulomb-arrested film (s1, d 259 nm, spheres and partners doped): 3.682 um thick, solid fraction 0.432 (1.592 um per area)
FS, TH = 0.432, 3.682
bars = [('glass', res['CdSSe, $d$ 259 nm'], C['cdsse']), ('flat,\nper area', colour(lamu * 1000, incoh(0.15, FS * TH)), '#f4a3a3'),
        ('flat,\nper volume', colour(lamu * 1000, incoh(0.15 * FS, TH)), '#f4a3a3')]
for i, (lab, cc, col) in enumerate(bars):
    ax.bar(i, cc['C'], width=0.65, color=col, edgecolor='none')
    ax.text(i, cc['C'] + 1, f'{cc["C"]:.0f}', ha='center', fontsize=6)
ax.set_xticks(range(3)); ax.set_xticklabels([b[0] for b in bars], fontsize=6); ax.set_ylim(0, 58); ax.set_ylabel('Chroma $C$*')
ax.set_title('same CdSSe amount, black backing', fontsize=6.2)

save(fig, 'FigS4_absorbers')
