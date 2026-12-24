#!/usr/bin/env python
"""Solid-network metrics with a first-neighbour-shell bond rule, for the phi scan, MRJ and A. graafi.
The 20 nm gap rule of Table S3 leaves the frozen charged liquid without bonds below phi ~ 0.5 (its spheres do not come
that close), so here two spheres are bonded if their centre distance is below the first minimum r_min of their
radial distribution (pair-distance histogram / r^2, smoothed; first minimum after the first peak). Block metrics
(4 tomogram-sized blocks, same offsets as metrics_phi.py) and periodic-box metrics (network_metrics.py, file: bonds).
Writes shell_metrics.json and shell_periodic.log."""
import json, subprocess, sys, tempfile
from multiprocessing import Pool
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.spatial import cKDTree
H = Path(__file__).parent; W = H.parents[1]
sys.path.insert(0, str(W / 'tools')); sys.path.insert(0, str(H))
import hemmann_compare as HC
from metrics_phi import block_size

STRUCT = {p: H / f'yk_phi{p}_repel.gsd' for p in ('0.15', '0.20', '0.25', '0.30', '0.35', '0.385', '0.40', '0.45', '0.55', '0.60')}
STRUCT['0.50'] = W / 'mrj/yukawa_d30_repel.gsd'; STRUCT['MRJ'] = W / 'mrj/mrj_4x4x3.gsd'


def r_first_min(p, L=None, dmean=210.0):
    t = cKDTree(p, boxsize=L) if L is not None else cKDTree(p)
    pr = t.query_pairs(3.0 * dmean, output_type='ndarray')
    v = p[pr[:, 1]] - p[pr[:, 0]]
    if L is not None: v -= L * np.round(v / L)
    dist = np.linalg.norm(v, axis=1)
    edges = np.arange(0.5 * dmean, 3.0 * dmean, 2.0); h, _ = np.histogram(dist, edges); c = 0.5 * (edges[1:] + edges[:-1])
    g = gaussian_filter1d(h / c ** 2, 3)
    ipk = np.argmax(g); imin = ipk + np.argmin(g[ipk:ipk + int(0.8 * dmean / 2)])
    return float(c[imin]), float(c[ipk])


def shell_bonds(p, rmin, L=None):
    t = cKDTree(p, boxsize=L) if L is not None else cKDTree(p)
    return t.query_pairs(rmin, output_type='ndarray')


def one(name):
    shape = block_size(); size = shape * HC.VOX
    pp, rr, L = HC.load_spheres(STRUCT[name])
    rmin, rpk = r_first_min(pp, L, 2 * rr.mean())
    rng = np.random.default_rng(1); out = []
    for k in range(4):
        bp, br = HC.cut_block(pp, rr, L, size, rng.uniform(0, L))
        ms = HC.metrics(bp, shell_bonds(bp, rmin), size); ms['r_min_nm'] = rmin; ms['r_peak_nm'] = rpk
        out.append(dict(solid=ms))
    bonds = shell_bonds(pp, rmin, L)
    with tempfile.NamedTemporaryFile(suffix='.npy', delete=False) as f: np.save(f, bonds)
    per = subprocess.run([sys.executable, str(W / 'tools/network_metrics.py'), str(STRUCT[name]), '--bonds', f'file:{f.name}',
                          '--ps-only', '--label', name.replace('. ', '')], capture_output=True, text=True)
    line = per.stdout.strip().splitlines()[-1] if per.stdout.strip() else 'ERROR ' + per.stderr[-400:]
    print(f'{name}: r_min {rmin:.0f} nm (peak {rpk:.0f}), block Z {np.mean([o["solid"]["Z"] for o in out]):.2f}', flush=True)
    return name, out, line


def beetle():
    tm = np.load(HC.TOMO); from scipy import ndimage as ndi
    mask = tm['mask']; lo = []
    for ax in range(3):
        pr = ndi.uniform_filter1d(mask.mean(tuple(i for i in range(3) if i != ax)), 5); lo.append(np.flatnonzero(pr > 0.45)[0])
    size = block_size() * HC.VOX
    b = np.load(HC.TOMO_SPH); pt = b['position_nm'] - np.array(lo) * HC.VOX; r = b['diameter_nm'] / 2
    rmin, rpk = r_first_min(pt, None, 2 * r.mean())
    ms = HC.metrics(pt, shell_bonds(pt, rmin), size); ms['r_min_nm'] = rmin; ms['r_peak_nm'] = rpk
    print(f'A. graafi: r_min {rmin:.0f} nm (peak {rpk:.0f}), Z {ms["Z"]:.2f}', flush=True)
    return [dict(solid=ms)]


if __name__ == '__main__':
    with Pool(len(STRUCT)) as pool:
        res = pool.map(one, list(STRUCT))
    J = {n: o for n, o, _ in res}; J['A. graafi'] = beetle()
    json.dump(J, open(H / 'shell_metrics.json', 'w'), indent=1, default=float)
    open(H / 'shell_periodic.log', 'w').write('\n'.join(l for _, _, l in res) + '\n')
    print('done')
