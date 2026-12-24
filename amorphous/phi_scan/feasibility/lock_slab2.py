#!/usr/bin/env python
"""Cut a locked structure into a film slab exactly as prepare.py does for its phi (hue-matching scale from summary.json,
same 2921 nm window referenced to the PS spheres). Partners kept (slab_<dir>.gsd); prints partner type and volume fractions.
  python lock_slab.py lock040_rp25_n3_q40 0.40"""
import json, sys
from pathlib import Path
import numpy as np, gsd.hoomd
H = Path(__file__).parent; S = json.load(open(H.parent / 'summary.json'))
d, phis = sys.argv[1], sys.argv[2]; sc = S[phis]['scale']; T = 2921.0
src = Path(d) if d.endswith('.gsd') else H / d / 'B/final_frame.gsd'; d = Path(d).stem if d.endswith('.gsd') else d; fr = gsd.hoomd.open(str(src))[-1]
t = np.array(fr.particles.types)[fr.particles.typeid]; ps = np.char.startswith(t.astype(str), 'L')
L = np.asarray(fr.configuration.box[:3], float) * sc
x = np.asarray(fr.particles.position, float) * sc; r = np.asarray(fr.particles.diameter, float) / 2 * sc
x = (x + L / 2) % L - L / 2
win = T - 2 * r[ps].max(); z0 = -L[2] / 2
keep = (x[:, 2] >= z0) & (x[:, 2] < z0 + win)
x[:, 2] -= (x[keep & ps, 2] - r[keep & ps]).min() + 2150.4
keep &= (x[:, 2] - r) >= -2150.4 - 1e-3
g = gsd.hoomd.Frame(); g.configuration.box = [L[0], L[1], 4300.8, 0, 0, 0]; g.particles.types = fr.particles.types
for a in ('typeid', 'charge', 'mass'): setattr(g.particles, a, np.asarray(getattr(fr.particles, a))[keep])
g.particles.diameter = (2 * r[keep]).astype(np.float32); g.particles.position = x[keep].astype(np.float32); g.particles.N = int(keep.sum())
with gsd.hoomd.open(str(H / f'slab_{d}.gsd'), 'w') as o: o.append(g)
thick = (x[keep, 2] + r[keep]).max() - (x[keep, 2] - r[keep]).min(); A = L[0] * L[1] * thick
v = lambda m: (4 / 3 * np.pi * r[m] ** 3).sum() / A
print(json.dumps(dict(slab=f'slab_{d}.gsd', partner_type=fr.particles.types[3] if len(fr.particles.types) > 3 else None, n_PS=int((keep & ps).sum()), n_partner=int((keep & ~ps).sum()),
                      phi_PS=round(v(keep & ps), 4), phi_partner=round(v(keep & ~ps), 4), film_nm=round(thick, 1))))
