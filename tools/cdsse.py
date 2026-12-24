"""CdS(1-x)Se(x) nanocrystals in polystyrene, as an effective medium.
- CdS n,k: Treharne et al. (refractiveindex.info, main/CdS/nk/Treharne; thin film, 0.3-1.7 um?).
- Alloy: rigid shift of the CdS spectrum in photon energy by dE = Eg(x) - Eg(CdS);
  Eg(x) = 2.42(1-x) + 1.74x - 0.3x(1-x) eV (bowing ~0.3 eV). Edge broadening by alloy disorder is ignored.
- Mixing: Maxwell-Garnett, CdSSe spheres (volume fraction f) in PS (Sultanova Sellmeier). Particles assumed
  > ~10 nm (no quantum-confinement shift; otherwise choose a smaller x).
Sources (as cited in the manuscript): CdS n,k Treharne et al., J. Phys.: Conf. Ser. 286, 012038 (2011),
doi:10.1088/1742-6596/286/1/012038; end-member gaps Madelung, Semiconductors: Data Handbook (Springer 2004);
bowing 0.29 eV measured on alloyed nanocrystals, Swafford et al., JACS 128, 12299 (2006), doi:10.1021/ja063939e;
Maxwell Garnett, Phil. Trans. R. Soc. A 203, 385 (1904), doi:10.1098/rsta.1904.0024."""
import numpy as np, yaml
from pathlib import Path
_y = yaml.safe_load(open(Path(__file__).parent / 'media/nk/CdS_nk_Treharne.yml'))
_a = np.array([[float(v) for v in l.split()] for b in _y['DATA'] if b['type'].startswith('tabulated nk')
               for l in b['data'].strip().splitlines()])
_E = 1.23984 / _a[:, 0]; _o = np.argsort(_E); _E, _n, _k = _E[_o], _a[_o, 1], np.clip(_a[_o, 2], 0, None)
def Eg(x): return 2.42 * (1 - x) + 1.74 * x - 0.3 * x * (1 - x)
def eps_cdsse(L, x):
    E = 1.23984 / L + (Eg(0) - Eg(x))          # look up CdS at the equivalent energy
    n = np.interp(E, _E, _n); k = np.interp(E, _E, _k); return (n + 1j * k) ** 2
def eps_ps(L): return 1 + 1.4435 * L ** 2 / (L ** 2 - 0.020216)
def eps_mg(L, x, f):
    ei, em = eps_cdsse(L, x), eps_ps(L)
    return em * (ei + 2 * em + 2 * f * (ei - em)) / (ei + 2 * em - f * (ei - em))
def nk(L, x, f):
    s = np.sqrt(eps_mg(L, x, f)); return s.real, s.imag
if __name__ == '__main__':
    print('Treharne range %.0f-%.0f nm' % (1239.84 / _E.max(), 1239.84 / _E.min()))
    L = np.array([0.40, 0.45, 0.50, 0.55, 0.57, 0.59, 0.60, 0.61, 0.62, 0.65, 0.70, 0.80])
    for x in (0.2, 0.25, 0.3):
        print(f'x {x}: Eg {Eg(x):.2f} eV ({1239.84/Eg(x):.0f} nm); k_CdSSe ' + ' '.join(f'{int(l*1000)}:{np.sqrt(eps_cdsse(l,x)).imag:.2g}' for l in L))
    for x, f in [(0.25, 0.05), (0.25, 0.10), (0.25, 0.15), (0.25, 0.20)]:
        n, k = nk(L, x, f); n0 = np.sqrt(eps_ps(L))
        print(f'x {x} f {f}: k_eff ' + ' '.join(f'{int(l*1000)}:{kk:.2g}' for l, kk in zip(L, k)) + f' | n_eff-n_PS at 650 {np.interp(.65,L,n-n0):+.3f}')
