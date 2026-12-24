"""Fig. S1  FDTD set-ups: Meep and Tidy3D cells (to scale, xz sections), specular/diffuse separation, split runs."""
from style import *
import gsd.hoomd
from matplotlib.patches import Rectangle, Circle
from matplotlib.collections import PatchCollection
import cdsse

fig = plt.figure(figsize=(W2, 12.0 * CM))
gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 0.9], wspace=0.25, left=0.02, right=0.985, bottom=0.43, top=0.95)

# spheres: xz section (|y| < r) through the MRJ slab of the Meep runs (210 nm PS, 2.96 um thick)
fr = gsd.hoomd.open(WORK + 'mrj/mrj_slab.gsd')[-1]
P = np.asarray(fr.particles.position) / 1000; R = np.asarray(fr.particles.diameter) / 2000
Lx = float(fr.configuration.box[0]) / 1000
P[:, 2] -= (P[:, 2] - R).min(); TH = float((P[:, 2] + R).max())
cut = np.abs(P[:, 1]) < R; SEC = (P[cut][:, [0, 2]], np.sqrt(R[cut] ** 2 - P[cut, 1] ** 2))
GLASS, PML, BACK, FILM, RED = '#d6e4f2', '#cfcfcf', '#e6e6e6', C['pacs'], '#c0392b'
FS = 5.6


def arrow(ax, p0, p1, col, lw=1.0, ms=6):
    ax.annotate('', p1, p0, arrowprops=dict(arrowstyle='-|>', color=col, lw=lw, mutation_scale=ms, shrinkA=0, shrinkB=0),
                zorder=5)


def cell(ax, layers, planes, src, angle, title, right_labels, film_label_z, film_txt, w_txt):
    W = Lx
    for z0, z1, col in layers:
        ax.add_patch(Rectangle((-W / 2, z0), W, z1 - z0, fc=col, ec='none', zorder=0))
    xy, rr = SEC
    ax.add_collection(PatchCollection([Circle((x, z), q) for (x, z), q in zip(xy, rr)], fc=FILM, ec='none', zorder=2))
    for zp, lab, dz in planes:                                    # monitor planes, labels on the left
        ax.plot([-W / 2, W / 2], [zp, zp], color='k', lw=0.8, zorder=3)
        ax.text(-W / 2 - 0.1, zp + dz, lab, fontsize=FS, va='center', ha='right')
    zs, dz = src
    ax.plot([-W / 2, W / 2], [zs, zs], color=RED, lw=1.3, zorder=3)
    ax.text(-W / 2 - 0.1, zs + dz, 'source', fontsize=FS, va='center', ha='right', color=RED)
    th = np.radians(angle)
    for x in np.linspace(-W / 3, W / 3, 3):
        arrow(ax, (x, zs), (x + 0.5 * np.sin(th), zs - 0.5 * np.cos(th)), RED)
    for z, lab in right_labels:
        ax.text(W / 2 + 0.1, z, lab, fontsize=FS, va='center', ha='left')
    ax.text(W / 2 + 0.1, film_label_z, 'film\n' + film_txt, fontsize=FS, va='center', ha='left', color=FILM)
    zlo, zhi = layers[0][0], layers[-1][1]
    for xs in (-W / 2, W / 2):
        ax.plot([xs, xs], [zlo, zhi], color='0.25', lw=0.7, ls=(0, (3, 2)), zorder=3)
    ax.annotate('', (-W / 2, zlo - 0.3), (W / 2, zlo - 0.3), arrowprops=dict(arrowstyle='<->', lw=0.6, shrinkA=0, shrinkB=0))
    ax.text(0, zlo - 0.4, w_txt + ' µm, periodic in $x$ and $y$', fontsize=FS, ha='center', va='top')
    ax.set_xlim(-W / 2 - 1.2, W / 2 + 1.75); ax.set_ylim(zlo - 0.95, zhi + 0.05); ax.set_aspect('equal'); ax.axis('off')
    ax.set_title(title, fontsize=6.5, pad=3)


# A: Meep. Light from the glass side (glass on top after --flip-z); film on glass; air behind; PML = ideal black
dp, gap = 0.5, 0.5
zT = -gap; zsrc = TH + gap + 0.2; zR = zsrc - 0.1
ax = fig.add_subplot(gs[0]); panel(ax, 'A', x=0.0, y=1.0)
cell(ax, [(zT - 0.1 - dp, zT - 0.1, PML), (zT - 0.1, TH, 'white'), (TH, zsrc + 0.1, GLASS), (zsrc + 0.1, zsrc + 0.1 + dp, PML)],
     [(zR, '$R$', -0.13), (zT, '$T$', 0)], (zsrc, 0.13), 0, 'Meep (Fig. S2, films on glass)',
     [(zsrc + 0.1 + dp / 2, 'PML'), (TH + 0.35, 'glass, $n$ = 1.5'), (-0.3, 'air'), (zT - 0.1 - dp / 2, 'PML')], TH / 2, '≈ 2.9 µm', '3.7–4.0')

# B: Tidy3D. Light from air at normal or oblique incidence; backing half-space n_b through the PML
lm = 0.8; g2 = 0.5 * lm; zt = -g2; zs2 = TH + g2; zr = zs2 + 0.25 * lm; dp2 = 0.45
ax = fig.add_subplot(gs[1]); panel(ax, 'B', x=0.0, y=1.0)
cell(ax, [(zt - g2 - dp2, zt - g2, PML), (zt - g2, 0.0, BACK), (0.0, zr + g2, 'white'), (zr + g2, zr + g2 + dp2, PML)],
     [(zr, '$R$, $R_\\mathrm{0}$', 0.1), (zt, '$T$, $T_\\mathrm{0}$', 0)], (zs2, -0.12), 20, 'Tidy3D (main text, Fig. S2)',
     [(zr + g2 + dp2 / 2, 'PML'), (zs2 + 0.1, 'air'), (-g2 / 2 - 0.05, 'backing $n_b$'), (zt - g2 - dp2 / 2, 'PML')], TH / 2, '2.7–3.9 µm', '3.7–5.1')
ax.plot([Lx / 3, Lx / 3], [zs2, zs2 - 0.5], color=RED, lw=0.5, ls=':', zorder=5)
ax.text(Lx / 3 + 0.25, zs2 - 0.12, r'$\theta$', fontsize=6.5, color=RED, ha='center', va='center', zorder=6)

# C: specular / diffuse separation on the periodic supercell
ax = fig.add_subplot(gs[2]); panel(ax, 'C', x=0.0, y=1.0)
ax.add_patch(Rectangle((-1, -0.1), 2, 0.2, fc=FILM, ec='none'))
ax.text(0, -0.02, 'film, period $L$', fontsize=FS, ha='center', va='center', color='w')
arrow(ax, (-0.55, 1.1), (-0.04, 0.12), RED, 1.2, 7); ax.text(-0.6, 1.14, 'incident', fontsize=FS, color=RED, ha='center', va='bottom')
arrow(ax, (0.04, 0.12), (0.55, 1.1), 'k', 1.2, 7); ax.text(0.62, 1.14, 'specular\n(order 0)', fontsize=FS, ha='center', va='bottom')
for a_ in (-75, -55, -35, -12, 8, 50, 70):
    t = np.radians(a_); arrow(ax, (0, 0.12), (0.8 * np.sin(t), 0.12 + 0.8 * np.cos(t)), '0.55', 0.6, 5)
arrow(ax, (0, -0.12), (0, -1.0), 'k', 1.2, 7); ax.text(0.06, -0.95, 'order 0', fontsize=FS, ha='left', va='center')
for a_ in (-65, -40, -18, 22, 45, 68):
    t = np.radians(a_); arrow(ax, (0, -0.12), (0.75 * np.sin(t), -0.12 - 0.75 * np.cos(t)), '0.55', 0.6, 5)
ax.text(-1.05, 0.75, 'diffuse:\nall orders\n$m \\neq \\mathrm{0}$', fontsize=FS, color='0.4', ha='left', va='center')
ax.text(0, -1.25, '$\\sin\\theta_m = \\sin\\theta_\\mathrm{0} + m\\lambda/(nL)$\n$L$ = 3.7–5.1 µm: ≈ 70–500 open orders in air\n'
        'specular = order 0, diffuse = total $-$ specular', fontsize=FS, ha='center', va='top')
ax.set_xlim(-1.15, 1.15); ax.set_ylim(-2.05, 1.6); ax.set_aspect('equal'); ax.axis('off')
ax.set_title('specular and diffuse', fontsize=6.5, pad=3)

# D: split runs for a sharp absorption edge (CdSSe example)
ax = fig.add_axes([0.075, 0.085, 0.6, 0.29]); panel(ax, 'D', x=-0.1, y=1.03)
lam = np.arange(400, 801, 2.0); k = cdsse.nk(lam / 1000, 0.3, 0.15)[1]
ax.semilogy(lam, np.clip(k, 1e-7, None), color=C['cdsse'], lw=1.1)
ax.axvspan(545, 585, color=C['cdsse'], alpha=0.13, lw=0); ax.axvline(560, color=C['cdsse'], lw=0.6, ls='--')
for x0, x1, y, lab, col in ((400, 590, 0.4, 'run 1: absorbing pole medium (400–590 nm)', '#555555'),
                            (540, 800, 0.08, 'run 2: lossless, with the Kramers–Kronig index change (540–800 nm)', '#999999')):
    ax.plot([x0, x1], [y, y], color=col, lw=3, solid_capstyle='butt')
    ax.text(x0 + 3 if x0 == 400 else x1 - 3, y * 1.9 if x0 == 400 else y / 1.9, lab, fontsize=FS, ha='left' if x0 == 400 else 'right',
            va='bottom' if x0 == 400 else 'top')
ax.text(541, 1.5e-6, 'fit $L_p$: 545–585 nm\njoin: 560 nm (dashed)', fontsize=FS, ha='right', va='bottom', color=C['cdsse'])
ax.text(795, 1e-4, 'above the join:\n$R = R_\\mathrm{run\\,2}\\,\\exp(-\\sqrt{\\mathrm{4}\\pi k L_p/\\lambda})$', fontsize=FS, ha='right',
        va='center')
ax.set_xlim(400, 800); ax.set_ylim(1e-6, 3); ax.set_xlabel('Wavelength (nm)'); ax.set_ylabel('$k$ (CdS$_\\mathrm{0.7}$Se$_\\mathrm{0.3}$, 15 vol%)')
ax.set_title('split runs for a sharp absorption edge', fontsize=6.5, pad=3)
# E: parameter table
rows = [('', 'Meep', 'Tidy3D'), ('incidence', 'glass side, 0°', 'air side, 0°, 45°'),
        ('grid', '25 nm, uniform', '≥ 20 cells per $\\lambda$ in PS'), ('$\\lambda$ range (nm)', '400–1000', '400–800'), ('frequencies', '120', '101–151'),
        ('pulse', 'Gaussian', 'Gaussian'), ('PS index', '1.59', 'Sellmeier'), ('stop', 'fields 10$^{-\\mathrm{6}}$', 'fields 10$^{-\\mathrm{5}}$'),
        ('polarisation', '$x$, $y$ averaged', '$x$, $y$ averaged'), ('normalisation', 'empty glass cell', 'source power')]
ax = fig.add_axes([0.715, 0.085, 0.27, 0.29]); ax.axis('off'); panel(ax, 'E', x=-0.04, y=1.03)
for i, (a_, b_, c_) in enumerate(rows):
    y = 1 - i * 0.104; w = 'bold' if i == 0 else 'normal'
    ax.text(0.0, y, a_, fontsize=5.4, va='top', fontweight=w); ax.text(0.31, y, b_, fontsize=5.4, va='top', fontweight=w)
    ax.text(0.64, y, c_, fontsize=5.4, va='top', fontweight=w)
ax.plot([0, 1.02], [1 - 0.09, 1 - 0.09], color='k', lw=0.5); ax.set_xlim(0, 1.02); ax.set_ylim(0, 1.0)
save(fig, 'FigS2_FDTD_setups')
