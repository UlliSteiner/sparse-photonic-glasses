"""3D renderings of the four 210 nm structures for Fig. 2A, in the style of the A. graafi tomogram (Fig. 1A).

A 2 x 2 x 2 um block is cut from each periodic box (PS spheres only), voxelised at 15 nm (the tomogram's voxel size)
and rendered with render_voxels.render. Surfaces in a light tint of the structure's colour, cut faces in the full colour.
Writes struct3d_<key>.png and struct3d_meta.npz.
"""
import numpy as np
import gsd.hoomd
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from style import WORK, OUT, C
from render_voxels import render

STRUCTS = [('ideal30', 'amorphous/phi_scan/seeds/yk_phi0.30_s4_repel.gsd'), ('lock45', 'amorphous/phi_scan/feasibility/lock045_rp30_n3_q40/B/final_frame.gsd'),
           ('mrj', 'mrj/mrj_4x4x3.gsd'), ('stealthy30', 'amorphous/phi_scan/feasibility/stealthy_from_s4_chi0.40.gsd')]
BLOCK, VX = 2000.0, 15.0


def voxelise(path, prefix='L', block=BLOCK, vx=VX):
    """boolean mask of the spheres whose type starts with prefix, in a block x block x block nm cube (periodic images)"""
    fr = gsd.hoomd.open(WORK + path)[-1]; Lb = np.asarray(fr.configuration.box[:3])
    p = (np.asarray(fr.particles.position) + Lb / 2) % Lb
    t = np.array(fr.particles.types)[fr.particles.typeid]; r = np.asarray(fr.particles.diameter) / 2
    keep = np.char.startswith(t.astype(str), prefix); p, r = p[keep], r[keep]
    n = int(round(block / vx)); m = np.zeros((n, n, n), bool)
    g = (np.arange(n) + 0.5) * vx
    shifts = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)]) * Lb
    for c0, rr in zip(p, r):
        for c in c0 + shifts:                       # periodic images
            if np.any(c < -rr) or np.any(c > block + rr): continue
            lo = np.clip(((c - rr) / vx).astype(int), 0, n); hi = np.clip(((c + rr) / vx).astype(int) + 2, 0, n)
            if np.any(hi <= lo): continue
            X, Y, Z = np.meshgrid(g[lo[0]:hi[0]] - c[0], g[lo[1]:hi[1]] - c[1], g[lo[2]:hi[2]] - c[2], indexing='ij')
            m[lo[0]:hi[0], lo[1]:hi[1], lo[2]:hi[2]] |= X ** 2 + Y ** 2 + Z ** 2 <= rr ** 2
    return m


if __name__ == '__main__':
    for k, f in STRUCTS:
        m = voxelise(f); col = np.array(to_rgb(C[k]))
        img, meta = render(m, base_col=0.40 * col + 0.60, cut_col=0.70 * col + 0.18, S=2.4)
        plt.imsave(OUT + f'struct3d_{k}.png', img)
        print(k, 'phi in block %.3f' % m.mean(), img.shape)
    np.savez(OUT + 'struct3d_meta.npz', vx=VX, **meta)
