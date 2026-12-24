"""Fig. 3 (revised)  The four structures: 3D renderings (render_structs3d.py, 2 um blocks) and S_V(k) (cache_sv_v2.py).
Frozen liquid phi 0.30 and the phi 0.45 lock averaged over 4 realisations. Inset: log scale with each film's red (700 nm)
backscattering wavevector (hue-matched film sizes)."""
_ROOT = str(__import__('pathlib').Path(__file__).resolve().parents[2])  # repository root
import json
from style import *
import gsd.hoomd
from matplotlib.collections import PatchCollection
from matplotlib.patches import Circle

S = np.load(OUT + 'sv_cache_v2.npz')
A_ = _ROOT + '/amorphous/'; SUM = json.load(open(A_ + 'phi_scan/summary.json')); MRJ = json.load(open(A_ + 'phi045/mrj_scale.json'))
structs = [('ideal30', '', 'charged liquid, frozen', r'$\varphi$ 0.30 (optimum)'),
           ('lock45', '', 'Coulomb-arrested liquid', r'$\varphi$ 0.45, +40 mV partners'),
           ('mrj', '', 'MRJ jammed', r'$\varphi$ 0.63'),
           ('stealthy30', '', 'stealthy hyperuniform', r'from $\varphi$ 0.30, $\chi$ 0.40')]
svkey = dict(ideal30='ideal30', lock45='lock45', mrj='mrj', stealthy30='stealthy30')
kred = dict(ideal30=('0.30', None), lock45=('0.45', None), stealthy30=('0.30', None), mrj=(None, MRJ))
def qred(k):   # 4 pi n_eff d_film / 700 nm, d_film = 210 nm x hue scale x 0.9246
    p, m = kred[k]; ne, sc = (SUM[p]['n_eff'], SUM[p]['scale']) if p else (m['n_eff'], m['scale'])
    return 4 * np.pi * ne * 210 * sc * 0.9246 / 700

fig = plt.figure(figsize=(W1, 11.2 * CM))
go = fig.add_gridspec(2, 1, height_ratios=[2.25, 1.22], hspace=0.17, left=0.14, right=0.97, bottom=0.08, top=0.955)
gs = go[0].subgridspec(2, 2, wspace=0.04, hspace=0.26)
M = np.load(OUT + 'struct3d_meta.npz')
from render_voxels import proj
for i, (k, f, name, sub) in enumerate(structs):
    ax = fig.add_subplot(gs[i // 2, i % 2])
    img = plt.imread(OUT + f'struct3d_{k}.png'); ax.imshow(img, interpolation='lanczos')
    ax.set_xlim(-50 if i % 2 == 0 else 0, img.shape[1]); ax.set_ylim(img.shape[0], -5); ax.set_axis_off()
    ax.set_title(name, fontsize=6.2, pad=1)
    ax.text(0.5, -0.02, sub, transform=ax.transAxes, fontsize=5.5, va='top', ha='center')
    if i == 0: panel(ax, 'A', x=-0.30, y=1.1)
    if i == 2:   # 1 um bar along the left vertical edge of the block (not foreshortened)
        sh = M['shape']; cs = np.array([[a, b, c] for a in (0, sh[0]) for b in (0, sh[1]) for c in (0, sh[2])])
        xy = np.array([proj(M, q) for q in cs]); left = cs[np.argmin(xy[:, 0])].astype(float); left[2] = 0
        (x0, y0), (x1, y1) = proj(M, left), proj(M, left + np.array([0, 0, 1000 / float(M['vx'])]))
        ax.plot([x0 - 22] * 2, [y0, y1], color='k', lw=1.2, solid_capstyle='butt')
        ax.text(x0 - 30, (y0 + y1) / 2, '1 µm', fontsize=5.5, rotation=90, ha='right', va='center')

ax = fig.add_subplot(go[1]); panel(ax, 'B', x=-0.14, y=1.0)
for k, _, name, _ in structs:
    kd, Sv = S[svkey[k] + '_kd'], S[svkey[k] + '_S']; ax.plot(kd, np.convolve(Sv, np.ones(3) / 3, 'same'), color=C[k], lw=1.0, label=name)
ax.axhline(1, color='#c0c0c0', lw=0.5, zorder=0)
ax.set_xlim(0, 9); ax.set_ylim(0, 5.6); ax.set_xlabel('$k\\,d$'); ax.set_ylabel('$S_V(k)$')
short = dict(mrj='MRJ', stealthy30='stealthy', ideal30='frozen liquid 0.30', lock45='arrested 0.45')
h, l = ax.get_legend_handles_labels()
ax.legend(h, [short[k] for k, *_ in structs], loc='upper left', fontsize=5.2, labelspacing=0.25, borderaxespad=0.2,
          handlelength=1.2, handletextpad=0.4, ncol=2, columnspacing=0.8)

# inset: log scale, with the backscattering wavevector of red light (lambda 700 nm, n_eff 1.26)
ins = ax.inset_axes([0.08, 0.2, 0.42, 0.52])
for k, *_ in structs:
    ins.axvline(qred(k), color=C[k], lw=0.5, ls='--', zorder=0)
ins.text(min(qred(k) for k, *_ in structs) - 0.2, 1.5, 'red back-\nscattering', ha='right', va='top', fontsize=4.5, color='#b05050', linespacing=0.9)
for k, *_ in structs:
    kd, Sv = S[svkey[k] + '_kd'], S[svkey[k] + '_S']
    ins.semilogy(kd, np.clip(np.convolve(Sv, np.ones(3) / 3, 'same'), 1e-4, None), color=C[k], lw=0.7)
ins.set_xlim(0, 8); ins.set_ylim(8e-4, 6); ins.set_xticks([0, 4, 8]); ins.set_yticks([1e-3, 1e-2, 1e-1, 1])
ins.tick_params(labelsize=4.8, length=1.5, pad=1); ins.minorticks_off()
ins.set_xlabel('$k\\,d$', fontsize=4.8, labelpad=0); ins.set_title('$S_V$, log scale', fontsize=4.8, pad=1)

save(fig, 'Fig2_structures')
