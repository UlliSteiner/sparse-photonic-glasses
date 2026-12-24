"""Fig. 6 (revised)  Blue, green and red glasses from the phi 0.45 partner lock (Tidy3D, light from air, black backing,
pol. avg.). Green: CdS 15 vol% in the spheres (d 233 nm) and lutein 2 wt% (d 240 nm); red: CdSSe (265 nm), PR 254 (270 nm). A spectra, B CIE."""
from style import *
from matplotlib.path import Path
import cdsse, pr254, absorber_design as AD

fig = plt.figure(figsize=(W1, 10.4 * CM))
gs = fig.add_gridspec(2, 1, height_ratios=[1, 1.0], hspace=0.45, left=0.13, right=0.975, bottom=0.085, top=0.9)

# A (formerly B): reflectance spectra + swatches
ax = fig.add_subplot(gs[0]); panel(ax, 'A', x=-0.14, y=1.2)
def rd(f, col='R'):
    d = np.genfromtxt(OPT + f, delimiter=',', names=True); w = d['wavelength_nm'] if 'wavelength_nm' in d.dtype.names else d['wavelength_um'] * 1000
    o = np.argsort(w); return w[o], d[col][o]
c = np.genfromtxt(OPT + 'p45red_CdSSe_joined_polavg.csv', delimiter=',', names=True); p = np.genfromtxt(OPT + 'p45red_PR254_joined_polavg.csv', delimiter=',', names=True)
g = np.genfromtxt(OPT + 'p45green_CdS_joined_polavg.csv', delimiter=',', names=True); gl = np.genfromtxt(OPT + 'p45green_lut2_joined_polavg.csv', delimiter=',', names=True)
spec = [('blue, no absorber, $d$ 190 nm', *t3d('feas_lock045_rp30_n3_q40_194air_s20'), C['lock45'], '-'),
        ('no absorber, $d$ 235 nm', *t3d('p45green_noabs'), C['mrj'], ':'),
        ('green, CdS, $d$ 228 nm', g['wavelength_nm'], g['R_polavg'], '#2e9b3e', '-'),
        ('green, lutein, $d$ 240 nm', gl['wavelength_nm'], gl['R_polavg'], '#8fae1b', '--'),
        ('red, CdSSe, $d$ 259 nm', c['wavelength_nm'], c['R_polavg'], C['cdsse'], '-'),
        ('red, PR 254, $d$ 264 nm', p['wavelength_nm'], p['R_tail_scat'], C['pr254'], '-')]
res = {}
for i, (lab, w, R, col, ls) in enumerate(spec):
    cc = colour(w, R); res[lab] = cc
    ax.plot(w, R, color=col, ls=ls, lw=1.0, label=f'{lab}: $C$* {cc["C"]:.1f}, $h$ {cc["h"]:.0f}°')
    swatch(ax, cc['rgb'], (0.015 + 0.165 * i, 1.03, 0.145, 0.11))
    ax.text(0.0875 + 0.165 * i, 1.16, ['blue', 'none, 235', 'CdS', 'lutein', 'CdSSe', 'PR 254'][i], transform=ax.transAxes, ha='center', fontsize=5.5)
# ideal edge absorber (k 0.05 below 580 nm, none above), d 275 nm, x polarisation, split runs (results_v2.py edge())
def _rx(stem):
    d = np.genfromtxt(OPT + f'tidy3d/{stem}_RT.csv', delimiter=',', names=True); return d['wavelength_um'] * 1000, d['R']
wb, rb = _rx('p45red_edge580_blueside_x'); wr, rr = _rx('p45red_edge580_redside_x')
mb, mr = wb < 610, wr >= 610; we = np.r_[wb[mb], wr[mr]]; Re = np.r_[rb[mb], rr[mr]]; o = np.argsort(we); we, Re = we[o], Re[o]
ce = colour(we, Re)
ax.plot(we, Re, color='0.35', ls='-.', lw=0.8, label=f'red, ideal edge, $d$ 275 nm: $C$* {ce["C"]:.1f}, $h$ {ce["h"]:.0f}°')
ax.set_xlim(400, 800); ax.set_ylim(0, 0.75); ax.set_xlabel('Wavelength (nm)'); ax.set_ylabel('Reflectance')
ax.legend(loc='upper right', bbox_to_anchor=(1.0, 1.03), fontsize=4.8, borderaxespad=0.1, handlelength=1.3, labelspacing=0.25)

# B (formerly D): CIE red corner vs literature
ax = fig.add_subplot(gs[1])
lm = np.arange(380, 701, 1.0); X, Y, Z = F.cmf(lm); s = X + Y + Z; lx, ly = X / s, Y / s
loc = Path(np.c_[np.r_[lx, lx[0]], np.r_[ly, ly[0]]])
n = 500; gx, gy = np.meshgrid(np.linspace(0.05, 0.75, n), np.linspace(0.02, 0.75, n))
XYZ = np.stack([gx / gy, np.ones_like(gx), (1 - gx - gy) / gy], -1)
M = np.array([[3.2406, -1.5372, -0.4986], [-0.9689, 1.8758, 0.0415], [0.0557, -0.2040, 1.0570]])
# chromaticity at a fixed brightness close to that of the films (max linear channel 0.36), not lightened with white,
# so that the background at each film's (x, y) has the hue and about the lightness of its swatch in B
rgb = np.clip(XYZ @ M.T, 0, None); rgb = 0.36 * rgb / (rgb.max(-1, keepdims=True) + 1e-12)
rgb = np.where(rgb <= 0.0031308, 12.92 * rgb, 1.055 * rgb ** (1 / 2.4) - 0.055)
inside = loc.contains_points(np.c_[gx.ravel(), gy.ravel()]).reshape(gx.shape)
ax.imshow(np.dstack([rgb, inside.astype(float)]), extent=(0.05, 0.75, 0.02, 0.75), origin='lower', aspect='auto', zorder=0)
ax.plot(lx, ly, 'k', lw=0.6); ax.plot([0.64, 0.30, 0.15, 0.64], [0.33, 0.60, 0.06, 0.33], color='0.85', lw=0.6, ls=':')
xw, yw = 0.31271, 0.3290; ax.plot(xw, yw, '+', color='w', ms=6, mew=1.0)
# (no wavelength labels on the locus: without ticks they read as stray text)
jac = [('direct', 0.321, 0.324), ('inverse', 0.363, 0.314), ('poly', 0.375, 0.346), ('low $\\Delta n$', 0.375, 0.256), ('coated', 0.37, 0.362), ('combined', 0.508, 0.398)]
ax.scatter([q[1] for q in jac], [q[2] for q in jac], marker='s', s=14, c='#d0d0d0', edgecolors='k', lw=0.5, zorder=3, label='Jacucci 2020\n(2D FDTD, no absorber)')
# Jeon 2026 plot their red at (0.619, 0.290); their own spectrum (Fig. 6C) does not give this: mentioned in the caption
j = np.genfromtxt(OPT + 'lit_jeon2026_fig6C_red_digitised.csv', delimiter=',', names=True); cj = colour(j['lam_nm'], j['R_rel'])
ax.scatter(*cj['xy'], marker='*', s=55, facecolors='none', edgecolors='#5fe08a', lw=1.0, zorder=3, label='Jeon 2026 Au@SiO$_\\mathrm{2}$\n(from its spectrum)')
pur = lambda x, y: np.hypot(x - xw, y - yw) / np.hypot(0.64 - xw, 0.33 - yw)
for (lab, w, R, col, ls), short in zip(spec, ['this work, blue', 'this work, no absorber (235 nm)', 'this work, green (CdS)', 'this work, green (lutein)', 'this work, red (CdSSe)', 'this work, red (PR 254)']):
    xy = res[lab]['xy']                          # marker = rendered colour (swatch in B), outline = line colour in B
    ax.scatter(*xy, marker='D', s=70, c='w', edgecolors='k', lw=0.4, zorder=4)          # white ring: contrast on any background
    ax.scatter(*xy, marker='D', s=26, c=[np.clip(res[lab]['rgb'], 0, 1)], edgecolors=col, lw=1.1, zorder=5, label=short)
    print(lab, 'purity %.2f' % pur(*xy))
# ideal edge: drawn beneath the white rings, and again (clipped) inside the coloured centre of the PR 254 marker
ax.scatter(*ce['xy'], marker='D', s=26, facecolors='none', edgecolors='0.15', lw=0.9, zorder=3.5, label='ideal edge absorber (red)')
from matplotlib import transforms as mtr
from matplotlib.markers import MarkerStyle
_xy = res['red, PR 254, $d$ 264 nm']['xy']; _ms = MarkerStyle('D')
_r = np.sqrt(26) / 2                              # scatter size s = (marker extent in points)^2; unit 'D' path spans +-0.5
_clip = (_ms.get_path(), _ms.get_transform() + mtr.Affine2D().scale(_r * 2 / 72 * 0.80) + fig.dpi_scale_trans + mtr.ScaledTranslation(*_xy, ax.transData))
_top = ax.scatter(*ce['xy'], marker='D', s=26, facecolors='none', edgecolors='0.15', lw=0.9, zorder=6)
_top.set_clip_path(*_clip)
print('ideal edge purity %.2f' % pur(*ce['xy']), ce['xy'], res['red, PR 254, $d$ 264 nm']['xy'])
ax.set_xlim(0.1, 0.72); ax.set_ylim(0.03, 0.72); ax.set_xlabel('CIE $x$'); ax.set_ylabel('CIE $y$')
# legend flush with the right edge of the figure; the diagram stretches to fill the rest of the column
bb = ax.get_position()
lg = ax.legend(loc='center right', bbox_to_anchor=(0.998, bb.y0 + bb.height / 2), bbox_transform=fig.transFigure, fontsize=4.9,
               frameon=False, labelspacing=0.7, handletextpad=0.4, borderaxespad=0)
fig.canvas.draw(); lb = lg.get_window_extent().transformed(fig.transFigure.inverted())
ax.set_position([bb.x0, bb.y0, lb.x0 - 0.02 - bb.x0, bb.height])
w = lb.x0 - 0.02 - bb.x0; panel(ax, 'B', x=(0.012 - bb.x0) / w, y=1.04)   # letter aligned with A
save(fig, 'Fig5_colours')
