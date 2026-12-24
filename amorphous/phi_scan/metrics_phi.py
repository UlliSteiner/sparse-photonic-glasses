#!/usr/bin/env python
"""Hemmann et al. network metrics of the phi-scan structures (frozen charged liquid, d = 210 nm, unscaled), with the
exact procedure of SI Fig. S1 / Table S3 (tools/hemmann_compare.py): 4 blocks of the A. graafi tomogram size per
structure, solid network = surface gap < 20 nm, void network = SNOW pores on 15 nm voxels; plus the periodic-box
metrics (tools/network_metrics.py: alpha, alpha_v, h_b, A_v, A_b). phi = 0.50 (ideal lock), MRJ and A. graafi are
taken from network/hemmann_compare.json and periodic_solid_gap20.log, i.e. the Fig. S1 values.
Writes metrics_phi.json and metrics_phi_periodic.log."""
import json, subprocess, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi
H = Path(__file__).parent; W = H.parents[1]
sys.path.insert(0, str(W / 'tools'))
import hemmann_compare as HC

PHIS = ['0.15', '0.20', '0.25', '0.30', '0.35', '0.385', '0.40', '0.45', '0.55', '0.60']


def block_size():
    mask = np.load(HC.TOMO)['mask']
    lo, hi = [], []
    for ax in range(3):
        pr = ndi.uniform_filter1d(mask.mean(tuple(i for i in range(3) if i != ax)), 5)
        ok = np.flatnonzero(pr > 0.45); lo.append(ok[0]); hi.append(ok[-1] + 1)
    return np.array([hi[i] - lo[i] for i in range(3)])


def one(p):
    shape = block_size(); size = shape * HC.VOX
    pp, rr, L = HC.load_spheres(H / f'yk_phi{p}_repel.gsd')
    rng = np.random.default_rng(1); out = []
    for k in range(4):
        bp, br = HC.cut_block(pp, rr, L, size, rng.uniform(0, L))
        m = HC.voxelise(bp, br, tuple(shape))
        ps, bs = HC.sphere_network(bp, br, 20.0)
        try:
            ms = HC.metrics(ps, bs, size)
        except Exception as e:                       # too few bonds for a network
            ms = dict(error=str(e), Z=float(2 * len(bs) / max(len(ps), 1)))
        pv, bv, hv = HC.pore_network(~m); mv = HC.metrics(pv, bv, size)
        inner = np.all((pv > mv['d_nm']) & (pv < size - mv['d_nm']), 1); mv['pore_radius_nm'] = float(hv[inner].mean())
        ms['phi_voxel'] = mv['phi_voxel'] = float(m.mean())
        out.append(dict(solid=ms, void=mv))
        print(f'phi {p} block {k}: solid Z {ms.get("Z", float("nan")):.2f} | void Z {mv["Z"]:.2f} q6 {mv["q6"]:.3f}', flush=True)
    per = subprocess.run([sys.executable, str(W / 'tools/network_metrics.py'), str(H / f'yk_phi{p}_repel.gsd'), '--bonds', 'gap:20',
                          '--ps-only', '--label', p], capture_output=True, text=True)
    return p, out, per.stdout.strip().splitlines()[-1] if per.stdout.strip() else 'ERROR ' + per.stderr[-400:]


if __name__ == '__main__':
    with Pool(len(PHIS)) as pool:
        res = pool.map(one, PHIS)
    ref = json.load(open(W / 'amorphous/network/hemmann_compare.json'))
    J = {p: o for p, o, _ in res}
    J['0.50'] = ref['ideal lock']; J['MRJ'] = ref['MRJ']; J['A. graafi'] = ref['A. graafi']
    json.dump(J, open(H / 'metrics_phi.json', 'w'), indent=1, default=float)
    with open(H / 'metrics_phi_periodic.log', 'w') as f:
        for p, _, line in res: f.write(line + '\n')
    print('done')
