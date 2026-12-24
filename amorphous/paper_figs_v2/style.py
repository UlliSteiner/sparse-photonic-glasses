"""Shared PNAS figure style: 8.7 cm (1 col) / 17.8 cm (2 col), Arial 6-8 pt, upper-case bold panel letters,
vector PDF (Type 42 fonts) + 300 dpi PNG. Fixed colour per structure (validated categorical palette)."""
_ROOT = str(__import__('pathlib').Path(__file__).resolve().parents[2])  # repository root
import sys, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, _ROOT + '/tools')
import film_colour as F

CM = 1 / 2.54
W1, W2 = 8.7 * CM, 17.8 * CM
OPT = _ROOT + '/amorphous/optics/'
AM = _ROOT + '/amorphous/'
WORK = _ROOT + '/'
OUT = _ROOT + '/amorphous/paper_figs_v2/'

# one colour per structure, used in every figure
C = dict(ideal30='#6a4ce2', lock45='#257de0', stealthy30='#00b894', beetle='#1a1a1a', mrj='#8a8a8a', stealthy='#00b894', ideal='#6a4ce2', pacs='#257de0', uv='#f47230',
         dr1='#f2a600', cdsse='#ec4647', pr254='#a0307a', lit='#8a8a8a')

plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 7, 'axes.labelsize': 7, 'axes.titlesize': 7, 'xtick.labelsize': 6.5, 'ytick.labelsize': 6.5,
    'legend.fontsize': 6, 'legend.frameon': False, 'legend.handlelength': 1.6,
    'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
    'xtick.minor.size': 1.5, 'ytick.minor.size': 1.5, 'xtick.direction': 'out', 'ytick.direction': 'out',
    'axes.spines.top': False, 'axes.spines.right': False, 'lines.linewidth': 1.0, 'lines.markersize': 3.5,
    'mathtext.fontset': 'custom', 'mathtext.rm': 'Arial', 'mathtext.it': 'Arial:italic', 'mathtext.bf': 'Arial:bold',
    'mathtext.sf': 'Arial', 'mathtext.cal': 'Arial', 'mathtext.tt': 'Arial', 'mathtext.default': 'it',  # math in the same font as the text
    'pdf.fonttype': 42, 'ps.fonttype': 42, 'savefig.dpi': 300, 'figure.dpi': 150, 'axes.titlepad': 3,
})


def panel(ax, letter, x=-0.22, y=1.04):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=8, fontweight='bold', va='bottom', ha='left')


def save(fig, name):
    fig.savefig(OUT + name + '.pdf'); fig.savefig(OUT + name + '.png', dpi=300)
    print('wrote', name, '%.1f x %.1f cm' % tuple(fig.get_size_inches() * 2.54))


def colour(w, R):
    o = np.argsort(w); w, R = np.asarray(w, float)[o], np.asarray(R, float)[o]
    v = F.xyz(np.interp(F.L, w, R)); l, a, b = F.lab(v)
    return dict(L=l, C=np.hypot(a, b), h=np.degrees(np.arctan2(b, a)) % 360, rgb=F.srgb(v), xy=(v[0] / v.sum(), v[1] / v.sum()))


def meep(prefix, key='R'):
    x, y = np.load(OPT + prefix + '_x.npz'), np.load(OPT + prefix + '_y.npz')
    w = x['wavelength_um'] * 1000; o = np.argsort(w); return w[o], ((x[key] + y[key]) / 2)[o]


def t3d(prefix, key='R', pols=('x', 'y')):
    out = []
    for p in pols:
        d = np.genfromtxt(OPT + f'tidy3d/{prefix}_{p}_RT.csv', delimiter=',', names=True); out.append(d[key])
    w = d['wavelength_um'] * 1000; o = np.argsort(w); return w[o], np.mean(out, 0)[o]


def swatch(ax, rgb, rect, label=None, fs=5.5, edge='none'):
    """Colour patch in axes-fraction coordinates rect=(x0,y0,w,h)."""
    from matplotlib.patches import FancyBboxPatch
    ax.add_patch(FancyBboxPatch(rect[:2], rect[2], rect[3], boxstyle='round,pad=0,rounding_size=0.01', transform=ax.transAxes,
                                fc=rgb, ec=edge, lw=0.5, clip_on=False, zorder=5))
    if label:
        ax.text(rect[0] + rect[2] / 2, rect[1] - 0.015, label, transform=ax.transAxes, ha='center', va='top', fontsize=fs)
