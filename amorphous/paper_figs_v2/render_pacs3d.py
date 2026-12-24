"""3D rendering of the PACS-locked liquid with its partner particles for Fig. 4A (renderer: render_voxels.py).

A 0.9 x 0.9 x 0.9 um block of charged_lock/B (PS spheres 'L*', partners 'P*'), voxelised at 6 nm so that the 25 nm
partners are resolved. PS in light blue, partners in red. Writes pacs3d.png and pacs3d_meta.npz.
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from scipy import ndimage
from style import OUT, C
from render_voxels import render
from render_structs3d import voxelise

BLOCK, VX = 900.0, 6.0
ps = voxelise('charged_lock/B/final_frame.gsd', 'L', BLOCK, VX)
pa = voxelise('charged_lock/B/final_frame.gsd', 'P', BLOCK, VX)
lab = np.where(pa, 1, 0)
# every voxel takes the label of the nearest material voxel, so the smoothed iso-surface is coloured correctly
_, ind = ndimage.distance_transform_edt(~(ps | pa), return_indices=True); lab = lab[tuple(ind)]
blue, red = np.array(to_rgb(C['pacs'])), np.array(to_rgb('#c0392b'))
img, meta = render(ps | pa, S=2.0, labels=lab, smooth=0.8,
                   base_cols=[0.40 * blue + 0.60, 0.85 * red + 0.15], cut_cols=[0.70 * blue + 0.18, 0.75 * red])
plt.imsave(OUT + 'pacs3d.png', img)
np.savez(OUT + 'pacs3d_meta.npz', vx=VX, **meta)
print('PS phi %.3f, partner phi %.4f' % (ps.mean(), pa.mean()), img.shape)
