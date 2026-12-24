#!/usr/bin/env python
"""Volume-fraction scan of the frozen charged liquid (Yukawa MC, contact repulsion 44 kT, Debye length 30 nm at
d = 210 nm, tri-modal 195/210/225 nm), phi = 0.15-0.60. For each phi:
  1. S_V(k) summary (peak height, kd of peak, FWHM, low-k mean, S_V at the red backscattering wavevector) at d = 210 nm;
  2. scale factor s so that the coherent backscattering peak lambda_pk = 4 pi n_eff d / (k d)_pk equals that of
     phi = 0.50 at d = 210 nm (n_eff: Maxwell-Garnett, n_PS = 1.59 in air). The structure is rescaled as a whole
     (positions, diameters, box; i.e. kappa d is kept fixed);
  3. a film slab of the same thickness as the phi = 0.50 film in Fig. 3 (2.92 um; same cut as mrj/yukawa_d30_repel_slab.gsd).
Writes summary.json, sv_<phi>.npz, slab_<phi>.gsd and meep_cmds.sh."""
import json, sys
from pathlib import Path
import numpy as np, gsd.hoomd
H = Path(__file__).parent; W = H.parents[1]
sys.path.insert(0, str(W / 'tools')); from structure_summary import sv, summary

def mg(phi, ns=1.59):
    e = ns ** 2; return np.sqrt((e + 2 + 2 * phi * (e - 1)) / (e + 2 - phi * (e - 1)))

files = {0.50: W / 'mrj/yukawa_d30_repel.gsd'}
tag = lambda p: f'{p:.2f}' if round(p, 2) == p else f'{p:.3f}'
files.update({p: H / f'yk_phi{tag(p)}_repel.gsd' for p in (0.15, 0.20, 0.25, 0.30, 0.35, 0.385, 0.40, 0.45, 0.55, 0.60)})
res = {}
for p, f in sorted(files.items()):
    kd, S, phi, dm = sv(str(f)); ne = mg(phi); s = summary(kd, S, phi, dm, (700,), ne)
    lam = 4 * np.pi * ne * dm / s['kpk']
    res[p] = dict(phi=float(phi), n_eff=float(ne), d_mean=float(dm), peak=float(s['peak']), kd_peak=float(s['kpk']), fwhm=float(s['width']),
                  low=float(s['low']), S_red700=float(s['q'][700]), lam_pk_d210=float(lam))
    np.savez(H / f'sv_{tag(p)}.npz', kd=kd, S=S)
lam0 = res[0.50]['lam_pk_d210']
T = 2921.0                               # film thickness of the phi = 0.50 slab (nm)
cmds = []
for p, f in sorted(files.items()):
    sc = lam0 / res[p]['lam_pk_d210']; res[p]['scale'] = float(sc); res[p]['d_mean_scaled'] = float(210 * sc)
    fr = gsd.hoomd.open(str(f))[-1]
    L = np.asarray(fr.configuration.box[:3], float) * sc
    x = np.asarray(fr.particles.position, float) * sc; r = np.asarray(fr.particles.diameter, float) / 2 * sc
    x = (x + L / 2) % L - L / 2
    win = T - 2 * r.max()                # centre window so that the outer sphere surfaces span ~T
    z0 = -L[2] / 2; keep = (x[:, 2] >= z0) & (x[:, 2] < z0 + win)
    q = x[keep].copy(); q[:, 2] -= (q[:, 2] - r[keep]).min() + 2150.4
    g = gsd.hoomd.Frame(); g.configuration.box = [L[0], L[1], 4300.8, 0, 0, 0]; g.particles.types = fr.particles.types
    for a in ('typeid', 'charge', 'mass'): setattr(g.particles, a, np.asarray(getattr(fr.particles, a))[keep])
    g.particles.diameter = (2 * r[keep]).astype(np.float32); g.particles.position = q.astype(np.float32); g.particles.N = int(keep.sum())
    out = H / f'slab_{tag(p)}.gsd'
    with gsd.hoomd.open(str(out), 'w') as o: o.append(g)
    thick = float((q[:, 2] + r[keep]).max() - (q[:, 2] - r[keep]).min())
    res[p].update(n_slab=int(keep.sum()), film_nm=thick, box_xy_nm=float(L[0]))
    idx = ' '.join(f'{t}=1.59' for t in fr.particles.types)
    for pol in 'xy':
        cmds.append(f'python ../../tools/meep_film_RT.py slab_{tag(p)}.gsd --centre 0 0 -689 --half {L[0]/2000:.5f} {L[1]/2000:.5f} 1.6 '
                    f'--flip-z --pbc-images --index {idx} --pol {pol} -o film_{tag(p)}_{pol} > film_{tag(p)}_{pol}.out 2>&1')
    print(f"phi {tag(p)} (actual {res[p]['phi']:.3f}): peak {res[p]['peak']:.2f} at kd {res[p]['kd_peak']:.2f}, FWHM {res[p]['fwhm']:.2f}, "
          f"low-k {res[p]['low']:.3f}, n_eff {res[p]['n_eff']:.3f}, lam_pk(d210) {res[p]['lam_pk_d210']:.0f} nm -> d {210*sc:.0f} nm; "
          f"slab {res[p]['n_slab']} spheres, {thick:.0f} nm, box {L[0]:.0f} nm")
json.dump({tag(k): v for k, v in res.items()}, open(H / 'summary.json', 'w'), indent=1)
open(H / 'meep_cmds.sh', 'w').write('\n'.join(cmds) + '\n')
