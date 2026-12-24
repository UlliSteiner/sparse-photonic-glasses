"""Fig. 1  Benchmark: A. graafi structure and colour, and the gamut of measured photonic glasses."""
from style import *
import re

fig = plt.figure(figsize=(W2, 4.9 * CM))
gs = fig.add_gridspec(1, 3, width_ratios=[0.78, 1, 1.25], wspace=0.42, left=0.05, right=0.985, bottom=0.19, top=0.89)

# A: 3D rendering of the segmented tomogram (render_tomo3d.py)
ax = fig.add_subplot(gs[0])
img = plt.imread(OUT + 'tomo3d.png'); M = np.load(OUT + 'tomo3d_meta.npz')
ax.imshow(img, interpolation='lanczos')
def proj(p):   # voxel coordinates -> image pixels
    q = np.asarray(p, float) - M['c']
    return (q @ M['right'] - M['umin']) * M['S'], (M['vmax'] - q @ M['up']) * M['S']
sh = M['shape']; cs = np.array([[i, j, k] for i in (0, sh[0]) for j in (0, sh[1]) for k in (0, sh[2])])
xy = np.array([proj(p) for p in cs]); left = cs[np.argmin(xy[:, 0])]   # leftmost vertical edge of the block
p0 = left.astype(float); p0[2] = 0; p1 = p0 + np.array([0, 0, 1000 / float(M['vx'])])   # 1 um along z
(x0, y0), (x1, y1) = proj(p0), proj(p1)
xb = x0 - 18
ax.plot([xb, xb], [y0, y1], color='k', lw=1.4, solid_capstyle='butt')
ax.text(xb - 8, (y0 + y1) / 2, '1 µm', fontsize=6, va='center', ha='right', rotation=90)
# fill the whole grid cell with equal pixel aspect; image bottom on the axes bottom (aligned with the B/C x-axes)
bb = ax.get_position(); wpx = (bb.width * fig.get_figwidth()) / (bb.height * fig.get_figheight())
xl = (-60, img.shape[1]); hy = (xl[1] - xl[0]) / wpx
ax.set_aspect('auto'); ax.set_xlim(*xl); ax.set_ylim(img.shape[0], img.shape[0] - hy)
ax.set_axis_off()
ax.set_title('$A.\\ graafi$ FIB-SEM tomogram', fontsize=6.5)
panel(ax, 'A', x=-0.10)

# B: measured beetle spectra
ax = fig.add_subplot(gs[1]); panel(ax, 'B')
base = AM + 'beetle/raw_spectra/'
def spec(f):
    e = np.genfromtxt(base + f, skip_header=14); w, R = e[:, 0], np.convolve(e[:, 1] / 100, np.ones(9) / 9, 'same')
    k = (w > 385) & (w < 785); return w[k], R[k]
for f in ('scale_Reflection_05 (2).txt', 'scale_Reflection_02 (2).txt'):
    w, R = spec(f); ax.plot(w, R, color='#b0b0b0', lw=0.8)
w, R = spec('scale_Reflection_04 (2).txt'); cb = colour(w, R)
ax.plot(w, R, color=C['beetle'], lw=1.3)
ax.text(545, 0.24, f'best scale\n$C$* {cb["C"]:.1f}, $h$ {cb["h"]:.0f}°', fontsize=6)
ax.text(655, 0.125, 'other blue scales', fontsize=6, color='#808080')
swatch(ax, cb['rgb'], (0.74, 0.74, 0.2, 0.2))
ax.set_xlim(400, 780); ax.set_ylim(0, 0.4); ax.set_xlabel('Wavelength (nm)'); ax.set_ylabel('Reflectance')
ax.set_title('$A.\\ graafi$ blue scales (measured)', fontsize=6.5)

# C: gamut of measured glasses, C* vs hue
ax = fig.add_subplot(gs[2]); panel(ax, 'C')
rows = []
for line in open(AM + 'literature/colour_table.txt').readlines()[1:]:
    p = line.split()
    rows.append(dict(src=p[0], key=p[1], name=p[2], C=float(p[-9 if p[-1] == 'ext' else -8]), h=float(p[-6 if p[-1] == 'ext' else -5])))
def pick(r):
    if r['src'] != 'lit': return None
    k, n = r['key'], r['name']
    if k == 'yang2018' and re.search(r'_[ABC]_', n): return 'ord'
    if k == 'goerlitzer2018' and n.startswith('fig5a'): return 'ord'
    if k in ('hwang2019', 'hwang2021', 'magkiriadou2014', 'schertel2019') and 'crosspol' not in n and 'copol' not in n: return 'gl'
    if k == 'yang2018' and 'PEO' in n: return 'gl'
    return None
gl = [r for r in rows if pick(r) == 'gl']; od = [r for r in rows if pick(r) == 'ord']
ax.scatter([r['h'] for r in gl], [r['C'] for r in gl], s=9, c=C['lit'], lw=0, alpha=0.8, label=f'photonic glasses, measured ($n$ = {len(gl)})')
ax.scatter([r['h'] for r in od], [r['C'] for r in od], s=12, facecolors='none', edgecolors='#606060', lw=0.7, label='opals (iridescent)')
ax.scatter([cb['h']], [cb['C']], marker='*', s=60, c=C['beetle'], edgecolors='w', lw=0.5, zorder=4)
ax.annotate('$A.\\ graafi$', (cb['h'], cb['C']), xytext=(-6, -2), textcoords='offset points', ha='right', va='center', fontsize=6)
# this work (phi 0.45 partner lock): blue dried (supercritical) and wet; green (CdS, lutein) and red (CdSSe, PR 254), wet
cw = colour(*t3d('feas_lock045_rp30_n3_q40_194air_s20')); cp = colour(*t3d('p45_dry_cap0'))
def jn(f, col):
    d = np.genfromtxt(OPT + f, delimiter=',', names=True); return colour(d['wavelength_nm'], d[col])
pts = [(cp, 'D', C['pacs']), (cw, 'd', C['pacs']), (jn('p45green_CdS_joined_polavg.csv', 'R_polavg'), 'D', '#2e9b3e'),
       (jn('p45green_lut2_joined_polavg.csv', 'R_polavg'), 'D', '#8fae1b'),
       (jn('p45red_CdSSe_joined_polavg.csv', 'R_polavg'), 'D', C['cdsse']), (jn('p45red_PR254_joined_polavg.csv', 'R_tail_scat'), 'D', C['pr254'])]
for c_, m_, col in pts:
    ax.scatter([c_['h']], [c_['C']], marker=m_, s=22, c=col, edgecolors='w', lw=0.6, zorder=4)
# ideal case: frozen liquid at phi 0.30 (not arrestable), mean of four realisations
ci = [colour(*t3d(k)) for k in ['phiscan0.30_194air_s20'] + [f'phiscan0.30s{s}_194air_s20' for s in (2, 3, 4)]]
ci = dict(h=np.mean([c_['h'] for c_ in ci]), C=np.mean([c_['C'] for c_ in ci]))
ax.scatter([ci['h']], [ci['C']], marker='D', s=22, facecolors='none', edgecolors=C['pacs'], lw=0.8, zorder=4)
ax.annotate('ideal', (ci['h'], ci['C']), xytext=(-6, 0), textcoords='offset points', ha='right', va='center', fontsize=6, color=C['pacs'])
print('ideal', round(ci['h']), round(ci['C'], 1))
ax.annotate('this work\n(dried)', (cp['h'], cp['C']), xytext=(-6, 2), textcoords='offset points', ha='right', va='center', fontsize=6, color=C['pacs'])
ax.annotate('green', (pts[2][0]['h'], pts[2][0]['C']), xytext=(0, -8), textcoords='offset points', ha='center', va='center', fontsize=6, color='#2e9b3e')
ax.annotate('lutein', (pts[3][0]['h'], pts[3][0]['C']), xytext=(6, 0), textcoords='offset points', ha='left', va='center', fontsize=5.5, color='#7a9417')
ax.annotate('red', (pts[4][0]['h'], pts[3][0]['C']), xytext=(5, -3), textcoords='offset points', ha='left', va='center', fontsize=6, color=C['cdsse'])
print('this work', [(round(p[0]['h']), round(p[0]['C'], 1)) for p in pts])
ax.axhline(24, color='#c0c0c0', lw=0.6, ls='--', zorder=0); ax.text(5, 25, 'best measured glass', fontsize=5.5, color='#808080')
ax.set_xlim(0, 360); ax.set_xticks(range(0, 361, 90)); ax.set_ylim(0, 88); ax.set_yticks(range(0, 81, 20))
ax.set_xlabel('Hue angle $h_{ab}$ (°)'); ax.set_ylabel('Chroma $C$*')
ax.legend(loc='upper left', fontsize=5.5, handletextpad=0.3, borderaxespad=0.1, ncol=1)
ax.set_title('Chroma vs hue (CIELAB, D65)', fontsize=6.5)
save(fig, 'Fig1_benchmark')
