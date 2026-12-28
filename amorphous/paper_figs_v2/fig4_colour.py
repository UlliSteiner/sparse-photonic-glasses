"""Fig. 4 (revised)  Colour of the four structures and of the dried use case (Tidy3D, hue-matched films ~2.9 um,
dispersive PS, light from air, ideal black backing, pol. avg.).
A spectra of the cast (frozen liquid phi 0.30 and phi 0.45 lock: mean spectrum of 4 realisations; C* mean +- s.d.)
B C* vs S_V peak height; C C* vs S_V at the red (700 nm) backscattering wavevector of each film
D S_V of the phi 0.45 film: liquid, partner-locked, dried without / with capillary forces; E their spectra."""
_ROOT = str(__import__('pathlib').Path(__file__).resolve().parents[2])  # repository root
import json
from style import *
S = np.load(OUT + 'sv_cache_v2.npz'); SS = json.load(open(OUT + 'sv_summary_v2.json'))
A_ = _ROOT + '/amorphous/'; SUM = json.load(open(A_ + 'phi_scan/summary.json')); MRJ = json.load(open(A_ + 'phi045/mrj_scale.json'))
sm = lambda y: np.convolve(y, np.ones(3) / 3, 'same')
def spec(stems):
    ws, Rs, Cs = None, [], []
    for s in stems:
        w, R = t3d(s); ws = w if ws is None else ws; R = np.interp(ws, w, R); Rs.append(R); Cs.append(colour(ws, R)['C'])
    R = np.mean(Rs, 0); return ws, R, colour(ws, R), np.mean(Cs), (np.std(Cs, ddof=1) if len(Cs) > 1 else 0)
def qred(p):
    ne, sc = (SUM[p]['n_eff'], SUM[p]['scale']) if p != 'mrj' else (MRJ['n_eff'], MRJ['scale'])
    return 4 * np.pi * ne * 210 * sc * 0.9246 / 700
def s_at(key, p): return float(np.interp(qred(p), S[key + '_kd'], sm(S[key + '_S'])))
cast = [('ideal30', ['phiscan0.30_194air_s20'] + [f'phiscan0.30s{s}_194air_s20' for s in (2, 3, 4)], 'ideal30', '0.30', 'frozen liquid, $\\phi$ 0.30', 'ideal'),
        ('lock45', ['feas_lock045_rp30_n3_q40_194air_s20'] + [f'p45_lock_s{s}' for s in (2, 3, 4)], 'lock45', '0.45', 'arrested liquid, $\\phi$ 0.45', 'arrested'),
        ('stealthy30', ['feas_stealthy_from_s4_chi0.40_194air_s20'], 'stealthy30', '0.30', 'stealthy', 'stealthy'),
        ('mrj', ['p45_mrj'], 'mrj', 'mrj', 'MRJ', 'MRJ')]
dry = [('liq', ['phiscan0.45_194air_s20'], 'liquid45', 'liquid (frozen)', '#b9b0f0', ':'),
       ('wet', cast[1][1], 'lock45', 'arrested, wet', C['lock45'], '-'),
       ('cap0', ['p45_dry_cap0'], 'dry45_cap0', 'dried, supercritical', '#0f4a96', '--'),
       ('cap20', ['p45_dry_cap20'], 'dry45_cap20', 'dried, capillary', '#9a9a9a', '-')]
fig = plt.figure(figsize=(W2, 9.4 * CM)); AX = {}
g = fig.add_gridspec(2, 1, hspace=0.36, left=0.065, right=0.985, bottom=0.098, top=0.891)
g1 = g[0].subgridspec(1, 3, width_ratios=[1.6, 1, 1], wspace=0.42); g2 = g[1].subgridspec(1, 2, width_ratios=[1, 1.6], wspace=0.3)
ax = fig.add_subplot(g1[0]); AX['A'] = ax; res = []
for i, (k, st, sk, p, name, sh) in enumerate(cast):
    w, R, c, mC, sC = spec(st); res.append((k, sh, mC, sC, SS[sk]['peak'], s_at(sk, p)))
    ax.plot(w, R, color=C[k], lw=1.0, label=name)
    swatch(ax, c['rgb'], (0.02 + 0.245 * i, 1.03, 0.22, 0.11), None)
    ax.text(0.02 + 0.245 * i + 0.11, 1.16, sh, transform=ax.transAxes, ha='center', va='bottom', fontsize=5.2)
    ax.text(0.02 + 0.245 * i + 0.11, 1.085, f'{mC:.1f}' + (f'±{sC:.1f}' if sC else ''), transform=ax.transAxes, ha='center', va='center', fontsize=5.0, color='w', zorder=6)
ax.set_xlim(400, 800); ax.set_ylim(0, 0.56); ax.set_xlabel('Wavelength (nm)'); ax.set_ylabel('Reflectance'); ax.legend(loc='upper right', fontsize=5.4)
extra = []
for k, st, sk, name, col, ls in dry[2:]:
    w, R, c, mC, sC = spec(st); extra.append((k, name, col, mC, SS[sk]['peak'], s_at(sk, '0.45')))
for L_, xi, xl in (('B', 4, '$S_V$ peak height'), ('C', 5, '$S_V$ at red backscattering')):
    ax = fig.add_subplot(g1[1 if L_ == 'B' else 2]); AX[L_] = ax
    for k, sh, mC, sC, pk, sr in res:
        x = pk if L_ == 'B' else sr; ax.errorbar(x, mC, yerr=sC or None, fmt='o', ms=4, color=C[k], mec='w', mew=0.5, capsize=1.5, zorder=3)
        ax.annotate(sh, (x, mC), xytext=(-4, 0) if k == 'mrj' else (4, 0), ha='right' if k == 'mrj' else 'left',
                    textcoords='offset points', fontsize=5.3, va='center')
    for k, name, col, mC, pk, sr in extra:
        x = pk if L_ == 'B' else sr; ax.plot(x, mC, 'v', ms=4, color=col, mec='w', mew=0.5, zorder=3)
        ax.annotate('dried' + (' (sc)' if k == 'cap0' else ' (cap)'), (x, mC), xytext=(4, 0) if k == 'cap0' else (0, 7), ha='left' if k == 'cap0' else 'center',
                    textcoords='offset points', fontsize=5.0, va='center', color='0.3')
    ax.set_xlabel(xl); ax.set_ylabel('Chroma $C$*'); ax.set_ylim(25, 68)
    if L_ == 'C':
        ax.set_xscale('log'); ax.set_xlim(8e-4, 0.4); ax.set_xticks([1e-3, 1e-2, 1e-1]); ax.minorticks_off()
    else: ax.set_xlim(2.9, 4.9)
ax = fig.add_subplot(g2[0]); AX['D'] = ax
for k, st, sk, name, col, ls in dry:
    ax.plot(S[sk + '_kd'], sm(S[sk + '_S']), color=col, ls='-' if k == 'liq' else ls, lw=2.6 if k == 'liq' else 1.0, label=name, zorder=0 if k == 'liq' else 2)
ax.set_xlim(3, 9); ax.set_ylim(0, 5.4); ax.set_xlabel('$k\\,d$'); ax.set_ylabel('$S_V(k)$'); ax.legend(loc='upper left', fontsize=5.2)
ax = fig.add_subplot(g2[1]); AX['E'] = ax
for i, (k, st, sk, name, col, ls) in enumerate(dry[1:]):
    w, R, c, mC, sC = spec(st); ax.plot(w, R, color=col, ls=ls, lw=1.0, label=f'{name}: $C$* {mC:.1f}' + (f' ± {sC:.1f}' if sC else ''))
    swatch(ax, c['rgb'], (0.55 + 0.15 * i, 0.5, 0.13, 0.13), None)
    ax.text(0.55 + 0.15 * i + 0.065, 0.48, ['wet', 'supercrit.', 'capillary'][i], transform=ax.transAxes, ha='center', va='top', fontsize=5.0)
ax.set_xlim(400, 800); ax.set_ylim(0, 0.52); ax.set_xlabel('Wavelength (nm)'); ax.set_ylabel('Reflectance'); ax.legend(loc='upper right', fontsize=5.4)
fig.canvas.draw(); rend = fig.canvas.get_renderer()
for L_, a in AX.items():
    bb = a.get_tightbbox(rend).transformed(fig.transFigure.inverted()); top = 0.985 if L_ in 'ABC' else bb.y1 + 0.01
    fig.text(max(bb.x0 - 0.004, 0.004), top, L_, fontsize=8, fontweight='bold', va='top', ha='left')
for r in res: print(r)
for e in extra: print(e)
save(fig, 'Fig3_colour')
