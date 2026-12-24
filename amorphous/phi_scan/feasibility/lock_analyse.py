#!/usr/bin/env python
"""Bridging analysis of the phi = 0.30 partner locks: partner-PS contacts (surface gap < 20 nm, as Fig. 4B), PS-PS bridges
(two PS spheres touching the same partner), bridged neighbours per PS, unbridged fraction, largest connected cluster,
direct PS-PS contacts, and S_V of the PS spheres before and after the lock. Writes lock_analysis.json."""
import json, sys
from pathlib import Path
import numpy as np, gsd.hoomd
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
H = Path(__file__).parent; W = H.parents[2]
sys.path.insert(0, str(W / 'tools')); from structure_summary import sv, summary
def load(fn):
    f = gsd.hoomd.open(str(fn))[-1]; L = np.asarray(f.configuration.box[:3], float)
    t = np.array([f.particles.types[i] for i in f.particles.typeid]); p = (np.asarray(f.particles.position, float) + L / 2) % L
    return p, np.asarray(f.particles.diameter, float) / 2, t, L
out = {}
SUM = json.load(open(H.parent / 'summary.json'))
for d in sorted(H.glob('lock*_rp*_n*')):
    if not d.is_dir(): continue
    pre = d.name.split('_')[0][4:7]; phis = '0.30' if pre == '' else pre[0] + '.' + pre[1:]
    neff = SUM[phis]['n_eff'] if phis in SUM else SUM['0.50']['n_eff']
    fn = d / 'B/final_frame.gsd'
    if not fn.exists(): continue
    p, r, t, L = load(fn); ps = np.char.startswith(t, 'L'); pa = ~ps
    P, R, Q, RQ = p[ps], r[ps], p[pa], r[pa]
    tr = cKDTree(P, boxsize=L); nPS = len(P)
    # partner - PS contacts
    lst = tr.query_ball_point(Q, RQ.max() + R.max() + 20.0)
    cont = []
    for k, js in enumerate(lst):
        js = np.array(js, int)
        if len(js) == 0: cont.append(js); continue
        v = P[js] - Q[k]; v -= L * np.round(v / L); g = np.linalg.norm(v, axis=1) - R[js] - RQ[k]
        cont.append(js[g < 20.0])
    npc = np.array([len(c) for c in cont])
    pairs = set()
    for c in cont:
        for a in range(len(c)):
            for b in range(a + 1, len(c)):
                pairs.add((min(c[a], c[b]), max(c[a], c[b])))
    pairs = np.array(sorted(pairs)) if pairs else np.zeros((0, 2), int)
    Zb = np.bincount(pairs.ravel(), minlength=nPS)
    A = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(nPS, nPS))
    ncomp, lab = connected_components(A, directed=False); big = np.bincount(lab).max() / nPS
    # direct PS-PS contacts
    pp = tr.query_pairs(2 * R.max() + 20.0, output_type='ndarray'); v = P[pp[:, 1]] - P[pp[:, 0]]; v -= L * np.round(v / L)
    gpp = np.linalg.norm(v, axis=1) - R[pp].sum(1); Zc = 2 * (gpp < 20.0).sum() / nPS
    # partners per PS (touching)
    touch = np.bincount(np.concatenate(cont) if len(cont) else np.array([], int), minlength=nPS)
    kd0, S0, phi0, dm0 = sv(str(d / 'start_A.gsd')); s0 = summary(kd0, S0, phi0, dm0, (700,), neff)
    kd1, S1, phi1, dm1 = sv(str(fn)); s1 = summary(kd1, S1, phi1, dm1, (700,), neff)
    o = dict(n_PS=int(nPS), n_partner=int(len(Q)), partner_radius=float(RQ.mean()),
             partner_PS_contacts_hist={int(k): int((npc == k).sum()) for k in range(npc.max() + 1)},
             frac_partners_bridging=float((npc >= 2).mean()), partners_touching_per_PS=float(touch.mean()),
             bridged_neighbours_per_PS=float(Zb.mean()), Zb_sd=float(Zb.std()), frac_PS_unbridged=float((Zb == 0).mean()),
             frac_PS_Zb_lt3=float((Zb < 3).mean()), frac_PS_Zb_ge6=float((Zb >= 6).mean()), largest_cluster=float(big),
             direct_PS_PS_contacts_per_PS=float(Zc),
             SV_before=dict(peak=float(s0['peak']), kd=float(s0['kpk']), fwhm=float(s0['width']), red=float(s0['q'][700])),
             SV_after=dict(peak=float(s1['peak']), kd=float(s1['kpk']), fwhm=float(s1['width']), red=float(s1['q'][700])))
    out[d.name] = o
    print(d.name, json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in o.items()}))
json.dump(out, open(H / 'lock_analysis.json', 'w'), indent=1)
