"""C*, L*, hue and peak of all Tidy3D films of the revised paper (light from air, ideal black backing unless stated).
Writes results_v2.json."""
import json, numpy as np
from style import colour, OPT
T = OPT + 'tidy3d/'
def rd(stem, key='R'):
    d = np.genfromtxt(T + f'{stem}_RT.csv', delimiter=',', names=True); return d['wavelength_um'] * 1000, d[key]
def pol(stem, pols='xy'):
    out = [rd(f'{stem}_{p}') for p in pols]; w = out[0][0]; o = np.argsort(w); return w[o], np.mean([r for _, r in out], 0)[o]
def edge(stem='p45red_edge580'):
    wb, rb = rd(f'{stem}_blueside_x'); wr, rr = rd(f'{stem}_redside_x')
    mb, mr = wb < 610, wr >= 610; w = np.r_[wb[mb], wr[mr]]; R = np.r_[rb[mb], rr[mr]]; o = np.argsort(w); return w[o], R[o]
def joined(f):
    d = np.genfromtxt(OPT + f, delimiter=',', names=True); return d['wavelength_nm'], d['R_tail_scat' if 'R_tail_scat' in d.dtype.names else d.dtype.names[1]]  # PR 254: non-absorbing tail (headline)
def c(w, R):
    q = colour(w, R); m = (w > 400) & (w < 800); i = np.argmax(np.where(m, R, 0))
    return dict(C=round(float(q['C']), 1), L=round(float(q['L']), 1), h=round(float(q['h'])), peak_nm=round(float(w[i])), Rpk=round(float(R[i]), 3),
                R_red=round(float(R[(w > 650) & (w < 750)].mean()), 3))
res = {}
lock = ['feas_lock045_rp30_n3_q40_194air_s20'] + [f'p45_lock_s{s}' for s in (2, 3, 4)]
for s in lock: res[s] = c(*pol(s))
# mean and s.d. from the unrounded C* of each realisation
v = [float(colour(*pol(s))['C']) for s in lock]; res['lock45_mean'] = dict(C=round(np.mean(v), 1), sd=round(np.std(v, ddof=1), 1), n=4)
ideal = ['glass_phi0.30_194air_s20'] + [f'phi030_s{s}_194air_s20' for s in (2, 3, 4)]
for k, s in dict(mrj='p45_mrj', stealthy30='feas_stealthy_from_s4_chi0.40_194air_s20', dry_cap0='p45_dry_cap0', dry_cap20='p45_dry_cap20',
                 black_glass='p45_lock_s1_sub1.5', a45='p45_lock_s1_a45', g08='p45_lock_g08', g12='p45_lock_g12', uv_dry='p45_uvdry',
                 green_noabs='p45green_noabs').items():
    try: res[k] = c(*pol(s))
    except OSError as e: res[k] = str(e)[:80]
for k, f in dict(beetle_block='p45_block_n156', beetle_voxel='Agraafi_voxel_n156_air_s20').items():
    try: res[k] = c(*pol(f, 'x'))
    except OSError as e: res[k] = str(e)[:80]
res['red_edge580_x'] = c(*edge())
for k, f in dict(red_CdSSe='p45red_CdSSe_joined_polavg.csv', red_PR254='p45red_PR254_joined_polavg.csv', green_CdS='p45green_CdS_joined_polavg.csv').items():
    try: res[k] = c(*joined(f))
    except OSError as e: res[k] = 'missing'
json.dump(res, open('results_v2.json', 'w'), indent=1)
for k, v in res.items(): print(f'{k:40s}', v)
