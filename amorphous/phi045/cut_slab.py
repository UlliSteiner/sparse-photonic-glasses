#!/usr/bin/env python
"""Cut a periodic structure into a film slab exactly as phi_scan/prepare.py: scale the whole structure by SCALE, keep
centres in a z window of 2921 nm - 2 r_max (PS) from the bottom of the box, shift so the lowest PS surface is at
-2150.4, box z 4300.8. Partners (non-L types) kept if their surface is above the substrate plane.
  python cut_slab.py in.gsd SCALE out.gsd"""
import json, sys
import numpy as np, gsd.hoomd
fn, sc, out = sys.argv[1], float(sys.argv[2]), sys.argv[3]; T = 2921.0
fr = gsd.hoomd.open(fn)[-1]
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
with gsd.hoomd.open(out, 'w') as o: o.append(g)
thick = (x[keep, 2] + r[keep]).max() - (x[keep, 2] - r[keep]).min(); A = L[0] * L[1] * thick
v = lambda m: (4 / 3 * np.pi * r[m] ** 3).sum() / A
print(json.dumps(dict(out=out, scale=sc, types=list(fr.particles.types), n_PS=int((keep & ps).sum()), n_partner=int((keep & ~ps).sum()),
                      phi_PS=round(v(keep & ps), 4), phi_partner=round(v(keep & ~ps), 4), film_nm=round(thick, 1), box_xy=round(L[0], 1))))
