"""Ideal short-pass (blue) absorber for a green glass, split like the red edge580 media.
Target: PS + absorber with k = 0.05 for 380 nm < lambda < EDGE (smooth 7 nm edge), zero elsewhere; dn from Kramers-Kronig.
blueside: PS + one Lorentz pole fitted to n and k over 400-SPLIT (absorbing run);
greenside: PS + one lossless pole fitted to the KK n over SPLIT-800 (lossless run).
usage: green_media.py EDGE_UM SPLIT_UM -> tools/media/PS_edge<edge>_k0.05_{blueside,greenside}.json"""
_ROOT = str(__import__('pathlib').Path(__file__).resolve().parents[3])  # repository root
import sys, numpy as np, tidy3d as td
from scipy.optimize import least_squares
C = td.C_0; fPS = C / np.sqrt(0.020216); edge, split = map(float, sys.argv[1:3]); tag = f'PS_edge{edge*1000:.0f}_k0.05'
nPS = lambda L: np.sqrt(1 + 1.4435 * L ** 2 / (L ** 2 - 0.020216))
kabs = lambda L: 0.05 / (1 + np.exp((L - edge) / 0.007)) / (1 + np.exp((0.38 - L) / 0.007))
w = np.linspace(C / 1.2, C / 0.25, 20000); kw = kabs(C / w)
def dn(L):   # KK for n: dn(w) = (2/pi) P int w' k(w') / (w'^2 - w^2) dw'
    out = []
    for w0 in C / np.atleast_1d(L):
        x = w * kw / (w ** 2 - w0 ** 2); x[np.abs(w - w0) < (w[1] - w[0])] = 0; out.append(2 / np.pi * np.trapezoid(x, w))
    return np.array(out)
def one(p, name): return td.Lorentz(eps_inf=1.0, coeffs=[(1.4435, fPS, 0.0), (p[0], C / p[1], p[2] * C / p[1])], name=name)
Lb = np.linspace(0.40, split, 120); Lg = np.linspace(split, 0.80, 120)
nb_t, kb_t = nPS(Lb) + dn(Lb), kabs(Lb); ng_t = nPS(Lg) + dn(Lg)
def rb(p):
    n, k = one(p, 'b').nk_model(C / Lb); return np.r_[n - nb_t, 2 * (k - kb_t)]
sb = least_squares(rb, [0.05, 0.45, 0.3], bounds=([0, 0.2, 0.02], [3, 0.7, 0.95])); mb = one(sb.x, tag + '_blueside')
rg = lambda p: one((p[0], p[1], 1e-4), 'g').nk_model(C / Lg)[0] - ng_t
sg = least_squares(rg, [0.03, 0.45], bounds=([0, 0.2], [2, split - 0.03])); mg = one((sg.x[0], sg.x[1], 1e-4), tag + '_greenside')
L = np.linspace(0.40, 0.80, 17)
print('target ', ' '.join(f'{l*1000:.0f}:{a:.3f}/{b:.3f}' for l, a, b in zip(L, nPS(L) + dn(L), kabs(L))))
for m in (mb, mg):
    n, k = m.nk_model(C / L); print(f'{m.name[-9:]:9s}', ' '.join(f'{l*1000:.0f}:{a:.3f}/{b:.3f}' for l, a, b in zip(L, n, k)))
    m.to_file(f'{_ROOT}/tools/media/{m.name}.json')
