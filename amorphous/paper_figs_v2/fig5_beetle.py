"""Fig. 5 (revised)  The phi 0.45 partner lock at the beetle hue (d 190 nm in the film, PS in air, light from the free surface,
ideal black backing, Tidy3D, polarisation-averaged unless stated). Dried = supercritical drying model."""
from style import *
base = AM + 'beetle/raw_spectra/'
e = np.genfromtxt(base + 'scale_Reflection_04 (2).txt', skip_header=14); k = (e[:, 0] > 385) & (e[:, 0] < 785)
wb, Rb = e[k, 0], np.convolve(e[:, 1] / 100, np.ones(9) / 9, 'same')[k]; cbt = colour(wb, Rb)

fig = plt.figure(figsize=(W2, 8.6 * CM))
gs = fig.add_gridspec(2, 3, wspace=0.42, hspace=0.62, left=0.065, right=0.985, bottom=0.115, top=0.89)
def beetle_line(ax, x0=None):
    ax.axhline(cbt['C'], color=C['beetle'], lw=0.7, ls='--', zorder=0)

# A: spectra vs beetle
ax = fig.add_subplot(gs[0, 0]); panel(ax, 'A', x=-0.27, y=1.12)
B0 = 'feas_lock045_rp30_n3_q40_194air_s20'; LOCKS = [B0] + [f'p45_lock_s{i}' for i in (2, 3, 4)]
w, R = t3d(B0); cp = colour(w, R)
wg, Rg = t3d('p45_dry_cap0'); cg = colour(wg, Rg)
wu, Ru = t3d('p45_uvdry'); cu = colour(wu, Ru)
ax.plot(wb, Rb, color=C['beetle'], lw=1.1, label='$A.\\ graafi$ (measured)')
ax.plot(w, R, color=C['pacs'], lw=1.1, label='arrested liquid $\\phi$ 0.45, wet')
ax.plot(wg, Rg, color='#0f4a96', lw=0.9, ls='--', label='arrested, dried (supercrit.)')
ax.plot(wu, Ru, color=C['uv'], lw=0.9, label='UV-arrested, dried (SI)')
ax.set_xlim(400, 780); ax.set_ylim(0, 0.6); ax.set_xlabel('Wavelength (nm)'); ax.set_ylabel('Reflectance')
ax.legend(loc='upper right', fontsize=5.2, borderaxespad=0.1)
for i, (c, lab) in enumerate(((cbt, 'beetle'), (cp, 'wet'), (cg, 'dried'), (cu, 'UV dried'))):
    swatch(ax, c['rgb'], (0.03 + 0.25 * i, 1.03, 0.2, 0.1)); ax.text(0.13 + 0.25 * i, 1.15, f'{lab} {c["C"]:.0f}', transform=ax.transAxes, ha='center', fontsize=5)

# B: angle dependence
ax = fig.add_subplot(gs[0, 1]); panel(ax, 'B', x=-0.27, y=1.12)
for pre, lab, ls in ((B0, '0°', '-'), ('p45_lock_s1_a45', '45°', ':')):
    w_, R_ = t3d(pre); c_ = colour(w_, R_); ax.plot(w_, R_, color=C['pacs'], ls=ls, lw=1.0, label=f'{lab}: $C$* {c_["C"]:.1f}')
ax.set_xlim(400, 780); ax.set_ylim(0, 0.5); ax.set_xlabel('Wavelength (nm)'); ax.set_ylabel('Reflectance')
ax.legend(loc='upper right', fontsize=5.5, title='incidence (s/p avg.)', title_fontsize=5.5)

# C: four independent realisations
ax = fig.add_subplot(gs[0, 2]); panel(ax, 'C', x=-0.27, y=1.12)
Cs = []
for i, pre in enumerate(LOCKS):
    w_, R_ = t3d(pre); c_ = colour(w_, R_); Cs.append(c_['C']); ax.plot(w_, R_, color=C['pacs'], lw=0.8, alpha=0.75)
ax.set_xlim(400, 780); ax.set_ylim(0, 0.5); ax.set_xlabel('Wavelength (nm)'); ax.set_ylabel('Reflectance')
ax.text(0.97, 0.95, f'4 independent\nrealisations\n$C$* {np.mean(Cs):.1f} ± {np.std(Cs, ddof=1):.1f}', transform=ax.transAxes, ha='right', va='top', fontsize=6)

# D: size dispersity
ax = fig.add_subplot(gs[1, 0]); panel(ax, 'D', x=-0.27, y=1.06)
sd = [4.9, 7.6, 11.5]; cd = [np.mean(Cs)] + [colour(*t3d(p))['C'] for p in ('p45_lock_g08', 'p45_lock_g12')]
ax.plot(sd, cd, '-o', color=C['pacs'], ms=3.5, lw=1.0)
ax.errorbar([4.9], [np.mean(Cs)], yerr=[np.std(Cs, ddof=1)], fmt='none', ecolor=C['pacs'], elinewidth=0.7, capsize=1.5)
beetle_line(ax); ax.text(4.3, cbt['C'] - 1.0, '$A.\\ graafi$ (best scale)', fontsize=5.5, va='top')
ax.axvspan(11, 13, color='#ececec', lw=0, zorder=0); ax.text(12, 55, 'beetle\n(SAXS)', ha='center', fontsize=5.5, va='top')
ax.set_xlim(4, 13); ax.set_ylim(25, 56); ax.set_xlabel('Size dispersity, s.d. (%)'); ax.set_ylabel('Chroma $C$*')

# E: backing and drying
ax = fig.add_subplot(gs[1, 1]); panel(ax, 'E', x=-0.27, y=1.06)
items = [('wet,\nideal black', B0, C['pacs']), ('wet, black\nglass $n$ 1.5', 'p45_lock_s1_sub1.5', C['pacs']),
         ('dried,\nsupercrit.', 'p45_dry_cap0', '#0f4a96'), ('dried,\ncapillary', 'p45_dry_cap20', '#9a9a9a'), ('UV-arrested,\ndried', 'p45_uvdry', C['uv'])]
for i, (lab, pre, col) in enumerate(items):
    w_, R_ = t3d(pre); _, D_ = t3d(pre, 'R_diff'); c_ = colour(w_, R_); cdf = colour(w_, D_)
    ax.plot([i, i], [c_['C'], cdf['C']], color=col, lw=0.6, alpha=0.6)
    ax.scatter([i], [c_['C']], s=22, c=col, edgecolors='w', lw=0.5, zorder=3)
    ax.scatter([i], [cdf['C']], s=16, facecolors='none', edgecolors=col, lw=0.8, zorder=3)
ax.scatter([], [], s=22, c='#606060', label='total'); ax.scatter([], [], s=16, facecolors='none', edgecolors='#606060', label='diffuse only')
beetle_line(ax); ax.set_xticks(range(len(items))); ax.set_xticklabels([q[0] for q in items], fontsize=4.6)
ax.set_xlim(-0.5, len(items) - 0.5); ax.set_ylim(24, 62); ax.set_ylabel('Chroma $C$*'); ax.legend(loc='lower right', fontsize=5.5, borderaxespad=0.1, ncol=2, columnspacing=1.0, handletextpad=0.2)
ax.text(-0.4, cbt['C'] + 0.5, '$A.\\ graafi$', fontsize=5.5, va='bottom')

# F: beetle structure vs PACS lock in identical optics
ax = fig.add_subplot(gs[1, 2]); panel(ax, 'F', x=-0.27, y=1.06)
for pre, lab, col in (('Agraafi_voxel_n156_air_s20', '$A.\\ graafi$ tomogram', C['beetle']), ('p45_block_n156', 'arrested liquid, same block', C['pacs'])):
    w_, R_ = t3d(pre, pols=('x',)); c_ = colour(w_, R_); ax.plot(w_, R_, color=col, lw=1.0, label=f'{lab}: $C$* {c_["C"]:.1f}')
ax.set_xlim(400, 780); ax.set_ylim(0, 0.8); ax.set_yticks([0, 0.2, 0.4, 0.6]); ax.set_xlabel('Wavelength (nm)'); ax.set_ylabel('Reflectance')
ax.legend(loc='upper right', fontsize=5.3, borderaxespad=0.1, title='$n$ = 1.56, tomogram-sized block, $x$ pol.', title_fontsize=5.3)
print('beetle', cbt['C'], 'PACS', cp['C'], 'UV', cu['C'], 'glass', cg['C'], 'ens', np.mean(Cs), np.std(Cs, ddof=1), 'disp', cd)
save(fig, 'Fig4_beetle_hue')
