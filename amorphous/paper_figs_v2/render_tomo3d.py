"""3D rendering of the segmented A. graafi FIB-SEM tomogram (voxel mask) for Fig. 1A (renderer: render_voxels.py).
Writes tomo3d.png (RGBA) and tomo3d_meta.npz (projection of the block corners, for the scale bar).
"""
import numpy as np
from scipy import ndimage
from style import AM, OUT

d = np.load(AM + 'beetle/agraafi_tomo_voxels.npz'); m = d['mask'].astype(np.float32); vx = float(d['voxel_nm'])
# crop 2 voxels of edge artefacts
m = m[2:-2, 2:-2, 2:-2]
lab, nl = ndimage.label(m > 0.5); sz = ndimage.sum(m > 0.5, lab, range(1, nl + 1))
m[np.isin(lab, 1 + np.flatnonzero(sz < 40))] = 0          # drop segmentation fragments (< 40 voxels, ~d/4)
from render_voxels import render
img, meta = render(m)
W, H, shape = meta['W'], meta['H'], meta['shape']
import matplotlib.pyplot as plt
plt.imsave(OUT + 'tomo3d.png', img)
np.savez(OUT + "tomo3d_meta.npz", vx=vx, **meta)
print('wrote tomo3d.png', W, H, 'block %.2f x %.2f x %.2f um' % tuple(shape * vx / 1000))
