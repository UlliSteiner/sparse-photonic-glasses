"""Interactive 3D viewer of the packings of Fig. 1A (A. graafi tomogram) and Fig. 2A (four 210 nm structures), plus the
phi 0.45 Coulomb-arrested liquid with its partner particles, for the SI. A slider shrinks the PS spheres about their centres.

Writes SI_3D_packings.html: one self-contained file (plain WebGL2, no external libraries or network access), so it
stays usable as an archived SI file.
  - Simulated structures: the same 2 x 2 x 2 um blocks as Fig. 2A (PS spheres of the periodic boxes, periodic images
    included). Spheres are ray-cast exactly and cut by the block faces; cut faces in the darker colour, as in Fig. 2A.
  - A. graafi: the segmented FIB-SEM mask as in Fig. 1A (2 edge voxels cropped, fragments < 40 voxels removed),
    smoothed (Gaussian, 1 voxel) and resampled to 30 nm, surface by surface nets; the block faces are closed, so cut
    faces show in the darker colour.
Colours and the initial view (azimuth 38 deg, elevation 24 deg, orthographic) follow render_voxels.py / Figs. 1A, 2A.
"""
import base64, gzip, json
import numpy as np
from scipy import ndimage
from matplotlib.colors import to_rgb
import gsd.hoomd
from style import AM, WORK, OUT, C
from render_structs3d import STRUCTS, BLOCK

NAMES = dict(ideal30=('charged liquid, frozen', 'φ 0.30 (optimum)'), lock45=('Coulomb-arrested liquid', 'φ 0.45, +40 mV partners'),
             mrj=('MRJ jammed', 'φ 0.63'), stealthy30=('stealthy hyperuniform', 'from φ 0.30, χ 0.40'))
LOCK = 'amorphous/phi_scan/feasibility/lock045_rp30_n3_q40/B/final_frame.gsd'   # phi 0.45 arrested liquid, realisation 1


def b64(a):
    """gzip-compressed, base64-encoded raw bytes (decoded in the page with DecompressionStream)"""
    return base64.b64encode(gzip.compress(np.ascontiguousarray(a).tobytes(), 9, mtime=0)).decode()


def spheres(path, block=BLOCK, prefix='L'):
    """PS spheres (type 'L...') of the last frame that intersect the block [0, block]^3, periodic images included;
    returns (n, 4) float32 [x, y, z, r] in um, centred on the block centre"""
    fr = gsd.hoomd.open(WORK + path)[-1]; Lb = np.asarray(fr.configuration.box[:3])
    p = (np.asarray(fr.particles.position) + Lb / 2) % Lb
    t = np.array(fr.particles.types)[fr.particles.typeid]; r = np.asarray(fr.particles.diameter) / 2
    keep = np.char.startswith(t.astype(str), prefix); p, r = p[keep], r[keep]
    out = []
    for s in np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)]) * Lb:
        q = p + s; d = np.clip(q, 0, block) - q                       # distance vector to the block
        hit = (d ** 2).sum(1) < r ** 2
        out.append(np.c_[q[hit], r[hit]])
    a = np.concatenate(out); a[:, :3] -= block / 2
    return (a / 1000).astype(np.float32)


def surface_nets(f, iso=0.5):
    """naive surface nets on the grid f (values at integer points); returns vertices (grid units) and quads"""
    nx, ny, nz = f.shape; s = f > iso
    corners = [(i, j, k) for k in (0, 1) for j in (0, 1) for i in (0, 1)]
    edges = [(a, b) for a in range(8) for b in range(a + 1, 8) if sum(x != y for x, y in zip(corners[a], corners[b])) == 1]
    cv = [f[i:nx - 1 + i, j:ny - 1 + j, k:nz - 1 + k] for i, j, k in corners]
    cs = [c > iso for c in cv]
    nin = sum(c.astype(np.int8) for c in cs); act = (nin > 0) & (nin < 8)
    acc = np.zeros(act.shape + (3,), np.float32); cnt = np.zeros(act.shape, np.float32)
    for a, b in edges:
        x = cs[a] != cs[b]
        t = np.where(x, (iso - cv[a]) / np.where(x, cv[b] - cv[a], 1), 0)
        pa, pb = np.array(corners[a], np.float32), np.array(corners[b], np.float32)
        acc += x[..., None] * (pa + t[..., None] * (pb - pa)); cnt += x
    idx = -np.ones(act.shape, np.int64); ii = np.argwhere(act); idx[act] = np.arange(len(ii))
    verts = ii + acc[act] / cnt[act][:, None]
    quads = []
    for ax in range(3):          # grid edges along ax with a sign change; the 4 cells around the edge form a quad
        sl0 = [slice(None)] * 3; sl1 = [slice(None)] * 3; sl0[ax] = slice(0, -1); sl1[ax] = slice(1, None)
        a, b = s[tuple(sl0)], s[tuple(sl1)]; x = a != b
        o = [o_ for o_ in range(3) if o_ != ax]
        crop = [slice(None)] * 3
        for o_ in o: crop[o_] = slice(1, -1)                          # edges with 4 neighbouring cells
        e = np.argwhere(x[tuple(crop)]); e[:, o[0]] += 1; e[:, o[1]] += 1
        flip = a[tuple(crop)][x[tuple(crop)]]
        def cell(d0, d1):
            c = e.copy(); c[:, o[0]] -= d0; c[:, o[1]] -= d1
            return idx[c[:, 0], c[:, 1], c[:, 2]]
        q = np.c_[cell(1, 1), cell(0, 1), cell(0, 0), cell(1, 0)]
        q[flip] = q[flip][:, ::-1]
        quads.append(q)
    return verts.astype(np.float32), np.concatenate(quads)


def tomogram(step=2):
    d = np.load(AM + 'beetle/agraafi_tomo_voxels.npz'); m = d['mask'].astype(np.float32); vx = float(d['voxel_nm'])
    m = m[2:-2, 2:-2, 2:-2]                                           # as render_tomo3d.py (Fig. 1A)
    lab, nl = ndimage.label(m > 0.5); sz = ndimage.sum(m > 0.5, lab, range(1, nl + 1))
    m[np.isin(lab, 1 + np.flatnonzero(sz < 40))] = 0
    shape_um = np.array(m.shape) * vx / 1000
    g = ndimage.gaussian_filter(m, 1.0)[::step, ::step, ::step]
    g = np.pad(g, 1)                                                  # closes the block faces (cut faces)
    v, q = surface_nets(g)
    gr = np.stack([ndimage.map_coordinates(gi, v.T, order=1) for gi in np.gradient(g)], 1)
    nrm = -gr / (np.linalg.norm(gr, axis=1, keepdims=True) + 1e-9)    # outward normals of the solid
    h = (vx * step) / 1000
    vu = (v - 1) * h + h / 2 - shape_um / 2                           # um, centred
    n = np.array(g.shape) - 1                                         # vertices in the outermost cell layer (between the
    lo, hi = v < 1, v > n - 1                                         # last data sample and the zero pad) form the caps:
    vu = np.where(lo, -shape_um / 2, np.where(hi, shape_um / 2, vu))  # put them exactly on the block faces
    vu = np.clip(vu, -shape_um / 2, shape_um / 2)
    cut = (lo | hi).any(1)
    tri = np.r_[q[:, [0, 1, 2]], q[:, [0, 2, 3]]].astype(np.uint32)
    return vu.astype(np.float32), np.round(nrm * 127).astype(np.int8), tri, cut.astype(np.uint8), shape_um


def tint(col, a, b):
    c = np.array(to_rgb(col)); return [round(float(x), 4) for x in a * c + b]


data = []
v, nrm, tri, cut, shp = tomogram()
data.append(dict(key='agraafi', name='A. graafi FIB-SEM tomogram', sub='segmented mask (Fig. 1A), 30 nm surface mesh',
                 kind='mesh', box=[round(float(x), 4) for x in shp], v=b64(np.round((v / shp + 0.5) * 65535).astype(np.uint16)), n=b64(nrm), t=b64(tri), c=b64(cut),
                 base=[0.70, 0.79, 0.92], cutc=[0.42, 0.53, 0.72]))
print('tomogram: %d vertices, %d triangles, block %.2f x %.2f x %.2f um' % (len(v), len(tri), *shp))
for k, f in STRUCTS:
    s = spheres(f)
    data.append(dict(key=k, name=NAMES[k][0], sub=NAMES[k][1] + ', PS spheres (Fig. 2A)', kind='spheres',
                     box=[BLOCK / 1000] * 3, s=b64(s), base=tint(C[k], 0.40, 0.60), cutc=tint(C[k], 0.70, 0.18)))
    print(k, len(s), 'spheres')

# 0.9 um block of the phi 0.45 Coulomb-arrested liquid with its partner particles (not shown in the main text)
ps, pa = spheres(LOCK, 900.0, 'L'), spheres(LOCK, 900.0, 'P')
blue, red = np.array(to_rgb(C['lock45'])), np.array(to_rgb('#c0392b'))
r4 = lambda c: [round(float(x), 4) for x in c]
data.append(dict(key='lock45p', name='arrested liquid with partners', sub='φ 0.45, PS spheres and partner particles',
                 kind='spheres', box=[0.9] * 3, s=b64(np.r_[ps, pa]), types=b64(np.r_[np.zeros(len(ps)), np.ones(len(pa))].astype(np.uint8)),
                 base=r4(0.40 * blue + 0.60), cutc=r4(0.70 * blue + 0.18), base2=r4(0.85 * red + 0.15), cut2=r4(0.75 * red)))
print('pacs4a', len(ps), 'PS,', len(pa), 'partners')

html = open(OUT + 'si_3d_template.html').read().replace('/*DATA*/null', json.dumps(data))
open(OUT + 'SI_3D_packings.html', 'w').write(html)
print('wrote SI_3D_packings.html, %.1f MB' % (len(html) / 1e6))
