#!/usr/bin/env python
"""Follow-up slabs. (a) lock_rp45_n3_q40 (best lock) cut exactly like prepare.py for phi 0.30 (scale 0.92103, same window),
partners kept (slab_lock45q40.gsd) and removed (slab_lock45q40_PSonly.gsd). (b) iso10 shrinkage with hue-compensated sizes:
slab_iso10.gsd scaled as a whole by d_scaled(0.385)/d_scaled(0.30) = 202.20/193.42 (slab_iso10_hue.gsd)."""
import json
from pathlib import Path
import numpy as np, gsd.hoomd
H = Path(__file__).parent; S = json.load(open(H.parent / 'summary.json'))
def write(fn, box, types, sel, fr, x, r):
    g = gsd.hoomd.Frame(); g.configuration.box = box; g.particles.types = types
    for a in ('typeid', 'charge', 'mass'): setattr(g.particles, a, np.asarray(getattr(fr.particles, a))[sel])
    g.particles.diameter = (2 * r[sel]).astype(np.float32); g.particles.position = x[sel].astype(np.float32); g.particles.N = int(sel.sum())
    with gsd.hoomd.open(str(H / fn), 'w') as o: o.append(g)
sc = S['0.30']['scale']; T = 2921.0
fr = gsd.hoomd.open(str(H / 'lock_rp45_n3_q40/B/final_frame.gsd'))[-1]
t = np.array(fr.particles.types)[fr.particles.typeid]; ps = np.char.startswith(t.astype(str), 'L')
L = np.asarray(fr.configuration.box[:3], float) * sc
x = np.asarray(fr.particles.position, float) * sc; r = np.asarray(fr.particles.diameter, float) / 2 * sc
x = (x + L / 2) % L - L / 2
win = T - 2 * r[ps].max(); z0 = -L[2] / 2
keep = (x[:, 2] >= z0) & (x[:, 2] < z0 + win)
x[:, 2] -= (x[keep & ps, 2] - r[keep & ps]).min() + 2150.4
keep &= (x[:, 2] - r) >= -2150.4 - 1e-3        # partners poking below the substrate plane dropped
box = [L[0], L[1], 4300.8, 0, 0, 0]
write('slab_lock45q40.gsd', box, fr.particles.types, keep, fr, x, r)
write('slab_lock45q40_PSonly.gsd', box, fr.particles.types, keep & ps, fr, x, r)
v = lambda m: (4 / 3 * np.pi * r[m] ** 3).sum()
thick = (x[keep, 2] + r[keep]).max() - (x[keep, 2] - r[keep]).min()
print('lock slab: PS', int((keep & ps).sum()), 'partners', int((keep & ~ps).sum()), 'partner r %.1f nm' % r[~ps].mean(),
      'phi PS %.3f phi partners %.3f, film %.0f nm' % (v(keep & ps) / (L[0] * L[1] * thick), v(keep & ~ps) / (L[0] * L[1] * thick), thick))
f = gsd.hoomd.open(str(H / 'slab_iso10.gsd'))[-1]; k = S['0.385']['d_mean_scaled'] / S['0.30']['d_mean_scaled']
Lb = np.asarray(f.configuration.box[:3], float); xb = np.asarray(f.particles.position, float); rb = np.asarray(f.particles.diameter, float) / 2
zb = (xb[:, 2] - rb).min(); xb[:, :2] *= k; xb[:, 2] = zb + (xb[:, 2] - zb) * k
write('slab_iso10_hue.gsd', [Lb[0] * k, Lb[1] * k, Lb[2], 0, 0, 0], f.particles.types, np.ones(len(xb), bool), f, xb, rb * k)
print('iso10_hue scale %.4f, d_mean %.1f nm, film %.0f nm' % (k, 2 * rb.mean() * k, ((xb[:, 2] + rb * k).max() - zb)))
