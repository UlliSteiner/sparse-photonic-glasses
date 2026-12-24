#!/usr/bin/env python
"""Hyperuniformity check of the phi 0.30 liquids/locks vs the phi 0.50 liquid and the stealthy packing (chi 0.40).
Periodic boxes, exact wavevectors. S_V: volume-weighted (as in the paper); S_N: sphere centres only.
H = S(k->0)/S(k_peak), S(k->0) from a fit a + b k^2 over k d < 0.45 k_peak d (hyperuniformity.py convention).
Random-size floor: an uncorrelated assignment of the tri-modal sizes gives S_V(0) >= 1 - <v>^2/<v^2>."""
_ROOT = str(__import__('pathlib').Path(__file__).resolve().parents[3])  # repository root
import sys, json
from pathlib import Path
import numpy as np, gsd.hoomd
H = Path(__file__).parent; sys.path.insert(0, str(H.parents[2] / 'tools'))
from structure_summary import sv
W = _ROOT + '/'
cases = [('phi 0.30 liquid seed 4 (10k sweeps)', W + 'amorphous/phi_scan/seeds/yk_phi0.30_s4_repel.gsd', 'L'),
         ('phi 0.30 liquid seed 1, 100k sweeps', str(H / 'long_phi0.30_repel.gsd'), 'L'),
         ('phi 0.30 seed 4 locked, PS', str(H / 'lock030s4_rp45_n3_q40/B/final_frame.gsd'), 'L'),
         ('phi 0.30 seed 4 locked, PS + partners', str(H / 'lock030s4_rp45_n3_q40/B/final_frame.gsd'), ''),
         ('phi 0.50 liquid (Fig. 3/5)', W + 'mrj/yukawa_d30_repel.gsd', 'L'),
         ('stealthy chi 0.40, phi 0.50', W + 'mrj/stealthy_chi0.40.gsd', '')]
def fitH(kd, S):
    Ss = np.convolve(S, np.ones(3) / 3, 'same'); i = np.argmax(np.where(kd > 4, Ss, 0)); kp = kd[i]
    m = kd < 0.45 * kp; A = np.vstack([np.ones(m.sum()), kd[m] ** 2]).T; a, b = np.linalg.lstsq(A, S[m], rcond=None)[0]
    return a, Ss[i], kp, float(S[m][:3].mean())
def sN(fn, kp):
    f = gsd.hoomd.open(fn)[-1]; L = np.asarray(f.configuration.box[:3], float); t = np.array(f.particles.types)[f.particles.typeid]
    m = np.char.startswith(t.astype(str), kp); p = (np.asarray(f.particles.position, float)[m] + L / 2) % L; d = np.asarray(f.particles.diameter, float)[m]
    v = (d / d.mean()) ** 3; floor = 1 - v.mean() ** 2 / (v ** 2).mean()
    return p, L, d.mean(), floor
out = {}
for lab, fn, kp in cases:
    kd, S, phi, dm = sv(fn, keep_prefix=kp)
    a, pk, kpk, s3 = fitH(kd, S)
    p, L, dmm, floor = sN(fn, kp)
    # number S(k) on the same shells (centres only), via unit weights
    import structure_summary as SS
    f = gsd.hoomd.open(fn)[-1]
    fo = gsd.hoomd.Frame(); fo.configuration.box = f.configuration.box; fo.particles.N = f.particles.N; fo.particles.types = f.particles.types
    fo.particles.typeid = f.particles.typeid; fo.particles.position = f.particles.position
    t = np.array(f.particles.types)[f.particles.typeid]; dd = np.asarray(f.particles.diameter, float).copy()
    m = np.char.startswith(t.astype(str), kp); dd[m] = dd[m].mean(); fo.particles.diameter = dd.astype(np.float32)
    tmp = __import__('tempfile').gettempdir() + '/hu.gsd'
    with gsd.hoomd.open(tmp, 'w') as o: o.append(fo)
    kdn, Sn, _, _ = sv(tmp, keep_prefix=kp)
    an, pkn, _, _ = fitH(kdn, Sn)
    out[lab] = dict(SV0=float(a), SV_peak=float(pk), H_V=float(a / pk), SV_lowest_k=s3, SN0=float(an), H_N=float(an / pkn), random_size_floor=float(floor))
    print('%-38s S_V(0) %.4f  peak %.2f  H_V %.4f | S_N(0) %.4f H_N %.4f | random-size floor %.4f' % (lab, a, pk, a / pk, an, an / pkn, floor), flush=True)
json.dump(out, open(H / 'hu_check.json', 'w'), indent=1)
