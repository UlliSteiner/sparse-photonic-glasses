"""Orthographic ray-cast rendering of a 3D voxel mask (numpy/scipy only), used for Figs. 1A and 2A.

Gaussian-smoothed mask, iso-level 0.5, Lambert + Blinn-Phong shading with normals from the density gradient. Where a
ray enters the block inside material, the cut face is drawn flat in a darker colour, so the three visible faces show
sections. render() returns the RGBA image and the projection data needed to place a scale bar.
"""
import numpy as np
from scipy import ndimage


def render(m, base_col=(0.70, 0.79, 0.92), cut_col=(0.42, 0.53, 0.72), S=3.2, az=38, el=24, smooth=0.9,
           labels=None, base_cols=None, cut_cols=None):
    """labels (int array, same shape as m) with base_cols/cut_cols (one RGB per label) colour several materials."""
    m = np.asarray(m, np.float32); base_col = np.asarray(base_col); cut_col = np.asarray(cut_col)
    if labels is not None: base_cols, cut_cols = np.asarray(base_cols), np.asarray(cut_cols)
    rho = ndimage.gaussian_filter(m, smooth)
    gx, gy, gz = np.gradient(rho)
    shape = np.array(rho.shape, float)

    # camera: orthographic, looking along -view; azimuth/elevation in degrees
    az, el = np.radians(az), np.radians(el)
    view = -np.array([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)])   # ray direction
    up0 = np.array([0, 0, 1.0]); right = np.cross(view, up0); right /= np.linalg.norm(right); up = np.cross(right, view)
    light = -view * 0.75 + up * 0.55 - right * 0.35; light /= np.linalg.norm(light)   # from the viewer, upper left
    half = (light - view) / np.linalg.norm(light - view)

    c = shape / 2
    corners = np.array([[i, j, k] for i in (0, shape[0]) for j in (0, shape[1]) for k in (0, shape[2])]) - c
    pu, pv = corners @ right, corners @ up
    pad = 4
    umin, umax, vmin, vmax = pu.min() - pad, pu.max() + pad, pv.min() - pad, pv.max() + pad
    W, H = int((umax - umin) * S), int((vmax - vmin) * S)
    U, V = np.meshgrid(np.linspace(umin, umax, W), np.linspace(vmax, vmin, H))
    o = c + U[..., None] * right + V[..., None] * up - view * shape.max() * 1.5     # ray origins (far in front)

    # ray/box intersection (slab method)
    inv = 1 / np.where(view == 0, 1e-12, view)
    t0 = (0 - o) * inv; t1 = (shape - 1 - o) * inv
    tn = np.minimum(t0, t1).max(-1); tf = np.maximum(t0, t1).min(-1)
    hit = tf > tn
    img = np.zeros((H, W, 4), np.float32)
    step = 0.5
    ii, jj = np.nonzero(hit)
    for a in range(0, len(ii), 40000):
        I, J = ii[a:a + 40000], jj[a:a + 40000]
        t = tn[I, J] + 1e-3; tend = tf[I, J]; oo = o[I, J]
        done = np.zeros(len(I), bool); col = np.zeros((len(I), 4), np.float32)
        first = True
        while not done.all():
            act = ~done & (t <= tend)
            if not act.any(): break
            p = oo[act] + t[act, None] * view
            val = ndimage.map_coordinates(rho, p.T, order=1, mode='nearest')
            inside = val >= 0.5
            idx = np.flatnonzero(act)[inside]
            if idx.size:
                q = p[inside]
                if first:   # entering inside chitin at the box face: cut face
                    cut = np.ones(idx.size, bool)
                else:
                    cut = np.zeros(idx.size, bool)
                n = np.stack([ndimage.map_coordinates(g, q.T, order=1, mode='nearest') for g in (gx, gy, gz)], -1)
                n = -n / (np.linalg.norm(n, axis=1, keepdims=True) + 1e-9)
                lam = np.clip(n @ light, 0, 1); spec = np.clip(n @ half, 0, 1) ** 40
                if labels is None: bc, cc = base_col, cut_col
                else:
                    li = np.clip(np.rint(q).astype(int), 0, np.array(labels.shape) - 1)
                    lab = labels[li[:, 0], li[:, 1], li[:, 2]]; bc, cc = base_cols[lab], cut_cols[lab]
                shade = (0.38 + 0.72 * lam)[:, None] * bc + 0.22 * spec[:, None]
                # cut faces: flat shading by the face normal
                if cut.any():
                    pc = q[cut]
                    fn = np.zeros_like(pc)
                    for ax_ in range(3):
                        lo, hi = np.abs(pc[:, ax_] - 0) < 1.0, np.abs(pc[:, ax_] - (shape[ax_] - 1)) < 1.0
                        fn[lo, ax_] = -1; fn[hi, ax_] = 1
                    fl = np.clip(fn @ light, 0, 1)
                    shade[cut] = (0.80 + 0.30 * fl)[:, None] * (cc if cc.ndim == 1 else cc[cut])
                col[idx, :3] = np.clip(shade, 0, 1); col[idx, 3] = 1
                done[idx] = True
            done[act & (t > tend)] = True
            t[act] += step; first = False
        # rays that never hit chitin see the dark interior (pores): faint grey so the block outline stays readable
        miss = col[:, 3] == 0
        col[miss] = [0.95, 0.96, 0.97, 1.0]
        img[I, J] = col

    meta = dict(umin=umin, vmax=vmax, S=S, right=right, up=up, view=view, c=c, shape=shape, W=W, H=H)
    return np.clip(img, 0, 1), meta


def proj(meta, p):
    """voxel coordinates -> image pixel coordinates (x, y)"""
    q = np.asarray(p, float) - meta['c']
    return (q @ meta['right'] - meta['umin']) * meta['S'], (meta['vmax'] - q @ meta['up']) * meta['S']
