#!/usr/bin/env python
"""Near-field comparison: frozen liquid (phi 0.30), partner lock (phi 0.45) and MRJ (phi 0.63), hue-matched films,
Tidy3D field monitor E3d, x polarisation, light from air at the top (-z), air backing. Run in the tidy3d env.
|E|^2 is normalised to the incident |E0|^2 from the specular (zero-order) transmitted field below the film.
Outputs: nearfield_compare.json, nearfield_slices.npz (the two field sections per structure shown in the figure),
../../paper_figs_v2/FigS_nearfield.png/pdf.   Usage: python nearfield_compare.py [case ...]
Without the monitor files (Zenodo, nearfield_monitors.zip) the figure is redrawn from nearfield_compare.json and
nearfield_slices.npz; this needs neither tidy3d nor the monitors."""
import json, sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
H = Path(__file__).parent; W = H.parents[2]
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'pdf.fonttype': 42, 'mathtext.fontset': 'custom', 'mathtext.rm': 'Arial',
                     'mathtext.it': 'Arial:italic', 'mathtext.bf': 'Arial:bold', 'mathtext.default': 'it'})
O = W / 'amorphous/optics/tidy3d'
IDX = ['--index', 'L98=PS', '--index', 'L105=PS', '--index', 'L112=PS']
CASES = {
 'liquid': dict(label='frozen liquid, $\\phi$ = 0.30', slab=W / 'amorphous/phi_scan/slab_0.30.gsd', extra=[], run='phiscan0.30_field_194air_s20_x'),
 'lock':   dict(label='Coulomb-arrested liquid, $\\phi$ = 0.45', slab=W / 'amorphous/phi045/slabs/slab_lock045_s1.gsd', extra=['--index', 'P30=PS'], run='p45_lock_s1_field_x'),
 'mrj':    dict(label='MRJ, $\\phi$ = 0.63', slab=W / 'amorphous/phi045/slabs/slab_mrj_hue.gsd', extra=[], run='p45_mrj_field_x'),
}
nPS = lambda lam: np.sqrt(1 + 1.4435 * lam ** 2 / (lam ** 2 - 0.020216))
def analyse(key):
    sys.path.insert(0, str(W / 'tools')); import tidy3d_film_RT as TF; import tidy3d as td
    C = CASES[key]
    a = TF.parse_args([str(C['slab']), '--unit', '0.0009246', '--flip-z', '--n-sub', '1.0', *IDX, *C['extra'], '--out', 'x'])
    xyz, r, n, (Lx, Ly), _ = TF.read_film(a); xyz, r, n = TF.periodic_images(xyz, r, n, Lx, Ly)
    xyz[:, 2] -= np.min(xyz[:, 2] - r); ztop = float(np.max(xyz[:, 2] + r))
    sd = td.SimulationData.from_file(str(O / (C['run'] + '.hdf5'))); mon = sd['E3d']
    X, Y, Z = (mon.Ex.coords[c].values for c in 'xyz'); F = mon.Ex.coords['f'].values; lams = td.C_0 / F
    RT = np.genfromtxt(O / (C['run'] + '_RT.csv'), delimiter=',', names=True)
    lam_pk = float(RT['wavelength_um'][np.argmax(RT['R'])])
    G = np.stack(np.meshgrid(X, Y, Z, indexing='ij'), -1).reshape(-1, 3)
    dd, ii = cKDTree(xyz).query(G, k=12); sd_ = dd - r[ii]                 # nearest SURFACE among the 12 nearest centres
    j = np.argmin(sd_, 1); ar = np.arange(len(G)); s1 = sd_[ar, j]; idx = ii[ar, j]; dist = dd[ar, j]; inside = s1 < 0
    del dd, ii, sd_
    cosx = np.abs((G[:, 0] - xyz[idx, 0]) / np.maximum(dist, 1e-9))
    m = (G[:, 2] > 0) & (G[:, 2] < ztop)
    out = dict(label=C['label'], ztop_um=ztop, lam_peak_um=lam_pk, R_peak=float(RT['R'].max()), vol_share_PS=float(inside[m].mean()), wl={})
    maps = {}
    for want in (lam_pk, 0.65):
        k = int(np.argmin(abs(lams - want))); lam = float(lams[k])
        E = {c: np.asarray(getattr(mon, c).isel(f=k).values) for c in ('Ex', 'Ey', 'Ez')}
        I = sum(np.abs(v) ** 2 for v in E.values()).reshape(-1)
        # incident |E0|^2 from the zero (specular) order below the film: |<E>_xy|^2 = T_spec |E0|^2 (exact for an air backing;
        # the laterally averaged |E|^2 there also contains diffusely transmitted and evanescent light and overestimates |E0|^2)
        b = Z < -0.02; Ts = float(np.interp(lam, RT['wavelength_um'], RT['T_spec']))
        E0sq = float(np.mean(sum(np.abs(E[c][:, :, b].mean((0, 1))) ** 2 for c in ('Ex', 'Ey')))) / Ts
        I = I / E0sq
        bins = np.arange(-0.10, 0.161, 0.01); cb = 0.5 * (bins[1:] + bins[:-1])
        prof = [float(I[m & (s1 >= lo) & (s1 < hi)].mean()) for lo, hi in zip(bins[:-1], bins[1:])]
        zb = np.unique(G[:, 2]); Iz = np.array([I[G[:, 2] == z].mean() for z in zb])
        thr = np.quantile(I[m], 0.99); hot = m & (I >= thr); shell = m & ~inside & (s1 < 0.03)
        out['wl'][f'{lam * 1000:.0f}'] = dict(
            lam_nm=lam * 1000, mean_I_film=float(I[m].mean()), I_PS_over_I_air=float(I[m & inside].mean() / I[m & ~inside].mean()),
            share_I_PS=float((I * inside)[m].sum() / I[m].sum()), I_p99=float(thr), hot_frac_air=float((~inside[hot]).mean()),
            hot_median_surface_dist_nm=float(np.median(s1[hot]) * 1000), hot_mean_abs_cos_to_E=float(cosx[hot & ~inside].mean()),
            shell_pole_over_equator=float(I[shell & (cosx > 0.8)].mean() / I[shell & (cosx < 0.3)].mean()),
            I_top_quarter=float(Iz[(zb > 0.75 * ztop) & (zb < ztop)].mean()), I_bottom_quarter=float(Iz[(zb > 0) & (zb < 0.25 * ztop)].mean()),
            I_vs_dist=dict(d_nm=(cb * 1000).tolist(), I=prof), depth=dict(depth_um=(ztop - zb).tolist(), I=Iz.tolist()))
        maps[lam] = I.reshape(len(X), len(Y), len(Z))
    return out, dict(X=X, Y=Y, Z=Z, xyz=xyz, r=r, ztop=ztop, maps=maps, lam_pk=lam_pk)
def sections(g):
    # x-z section through y = 0 and x-y section 0.6 um below the top, at the reflectance peak
    X, Y, Z = g['X'], g['Y'], g['Z']; lam = min(g['maps'], key=lambda l: abs(l - g['lam_pk'])); I3 = g['maps'][lam]
    iy = int(np.argmin(abs(Y))); iz = int(np.argmin(abs(Z - (g['ztop'] - 0.6))))
    return dict(X=X, Y=Y, Z=Z, xyz=g['xyz'], r=g['r'], ztop=g['ztop'], lam=lam, iy=iy, iz=iz, xz=I3[:, iy, :], xy=I3[:, :, iz])
keys = sys.argv[1:] or list(CASES)
if all((O / (CASES[k]['run'] + '.hdf5')).exists() for k in keys):
    res, geo = {}, {}
    for k in keys:
        res[k], g = analyse(k); geo[k] = sections(g)
        print(k, {w: {q: round(v, 3) for q, v in o.items() if isinstance(v, float)} for w, o in res[k]['wl'].items()}, flush=True)
    json.dump(res, open(H / 'nearfield_compare.json', 'w'), indent=1)
    np.savez_compressed(H / 'nearfield_slices.npz', **{f'{k}__{q}': np.asarray(v, dtype=np.float32 if q in ('xz', 'xy') else None)
                                                       for k, g in geo.items() for q, v in g.items()})
else:   # no monitors: redraw from the stored analysis and sections
    print('monitor files not found: redrawing from nearfield_compare.json and nearfield_slices.npz')
    res = json.load(open(H / 'nearfield_compare.json')); z = np.load(H / 'nearfield_slices.npz'); keys = [k for k in keys if k in res]
    geo = {k: {q: (z[f'{k}__{q}'] if z[f'{k}__{q}'].ndim else z[f'{k}__{q}'].item()) for q in
               ('X', 'Y', 'Z', 'xyz', 'r', 'ztop', 'lam', 'iy', 'iz', 'xz', 'xy')} for k in keys}
# figure: per structure an x-z section and an x-y section (0.6 um below the top) at its reflectance peak; bottom row: profiles
nc = len(keys); vmax = 8.0
fig = plt.figure(figsize=(17.8 / 2.54, 17 / 2.54))
gs = fig.add_gridspec(3, nc, height_ratios=[1, 1.1, 0.9], hspace=0.42, wspace=0.28)
for j, k in enumerate(keys):
    g = geo[k]; X, Y, Z, xyz, r, ztop = g['X'], g['Y'], g['Z'], g['xyz'], g['r'], g['ztop']
    lam, iy, iz = g['lam'], int(g['iy']), int(g['iz'])
    w = 1.5; sx = (X > -w) & (X < w); sy = (Y > -w) & (Y < w)          # common 3 x 3 um window
    ax = fig.add_subplot(gs[0, j])
    im = ax.imshow(g['xz'][sx, :].T, origin='lower', extent=(X[sx][0], X[sx][-1], Z[0], Z[-1]), cmap='magma', vmin=0, vmax=vmax)
    for c, rr in zip(xyz, r):
        if abs(c[1] - Y[iy]) < rr and abs(c[0]) < w + rr:
            ax.add_patch(plt.Circle((c[0], c[2]), np.sqrt(rr ** 2 - (c[1] - Y[iy]) ** 2), fill=False, ec='c', lw=0.25))
    ax.set_xlim(-w, w); ax.set_ylim(-0.1, ztop + 0.25); ax.axhline(ztop, color='w', lw=0.4, ls=':')
    ax.set_title(f"{res[k]['label']}\n{lam * 1000:.0f} nm (peak), $x$–$z$", fontsize=7); ax.set_xlabel('$x$ (µm)'); ax.set_ylabel('$z$ (µm)' if j == 0 else None)
    ax.text(0.02, 1.02, 'ABC'[j], transform=ax.transAxes, fontweight='bold', fontsize=9, va='bottom')
    ax = fig.add_subplot(gs[1, j])
    im = ax.imshow(g['xy'][np.ix_(sx, sy)].T, origin='lower', extent=(X[sx][0], X[sx][-1], Y[sy][0], Y[sy][-1]), cmap='magma', vmin=0, vmax=vmax)
    for c, rr in zip(xyz, r):
        if abs(c[2] - Z[iz]) < rr and abs(c[0]) < w + rr and abs(c[1]) < w + rr:
            ax.add_patch(plt.Circle((c[0], c[1]), np.sqrt(rr ** 2 - (c[2] - Z[iz]) ** 2), fill=False, ec='c', lw=0.25))
    ax.set_xlim(-w, w); ax.set_ylim(-w, w); ax.set_title(f'$x$–$y$, {ztop - Z[iz]:.1f} µm below the top', fontsize=7)
    ax.set_xlabel('$x$ (µm), $E$ along $x$'); ax.set_ylabel('$y$ (µm)' if j == 0 else None)
cax = fig.add_axes([0.92, 0.42, 0.012, 0.45]); fig.colorbar(im, cax=cax, label='$|E|^2/|E_\\mathrm{0}|^2$', extend='max')
cols = {'liquid': '#3b4cc0', 'lock': '#2ca02c', 'mrj': '#7f7f7f'}
sub = gs[2, :].subgridspec(1, 2, wspace=0.3); ax1 = fig.add_subplot(sub[0]); ax2 = fig.add_subplot(sub[1])
LAB = {'liquid': 'frozen liquid, 0.30', 'lock': 'arrested liquid, 0.45', 'mrj': 'MRJ, 0.63'}
for k in keys:
    o = min(res[k]['wl'].values(), key=lambda o: abs(o['lam_nm'] - 1000 * res[k]['lam_peak_um']))
    ax1.plot(o['I_vs_dist']['d_nm'], o['I_vs_dist']['I'], color=cols[k], label=f"{LAB[k]} ({o['lam_nm']:.0f} nm)")
    ax2.plot(o['depth']['depth_um'], o['depth']['I'], color=cols[k], label=f"{LAB[k]} ({o['lam_nm']:.0f} nm)")
ax1.axvline(0, ymax=0.68, color='0.5', lw=0.5, ls=':'); ax1.set_xlabel('distance to nearest sphere surface (nm; < 0 inside PS)'); ax1.set_ylabel('mean $|E|^2/|E_\\mathrm{0}|^2$'); ax1.set_ylim(1.0, 4.6); ax1.set_yticks([1.5, 2.0, 2.5, 3.0, 3.5]); ax1.legend(fontsize=5.5, frameon=False, loc='upper left')
ax2.axvline(0, color='0.5', lw=0.5, ls=':'); ax2.set_xlabel('depth below film top (µm)'); ax2.set_ylabel('laterally averaged $|E|^2/|E_\\mathrm{0}|^2$'); ax2.legend(fontsize=5.5, frameon=False)
ax1.text(-0.17, 1.02, 'D', transform=ax1.transAxes, fontweight='bold', fontsize=9); ax2.text(-0.17, 1.02, 'E', transform=ax2.transAxes, fontweight='bold', fontsize=9)
F = H.parents[1] / 'paper_figs_v2'                                      # with all other figures of the paper
fig.savefig(F / 'FigS_nearfield.png', dpi=300, bbox_inches='tight'); fig.savefig(F / 'FigS_nearfield.pdf', bbox_inches='tight')
print('wrote', F / 'FigS_nearfield.pdf')
print('saved', keys)
