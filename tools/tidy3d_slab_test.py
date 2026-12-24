"""Flat homogeneous slab of a Tidy3D medium JSON, normal incidence from air, air behind; compares FDTD R/T with
the transfer-matrix result from the medium's own nk_model. Diagnoses media that misbehave in the time domain."""
import argparse, json, numpy as np, tidy3d as td
p = argparse.ArgumentParser(); p.add_argument('medium'); p.add_argument('--d', type=float, default=3.9)
p.add_argument('--lmin', type=float, default=0.40); p.add_argument('--lmax', type=float, default=0.62)
p.add_argument('--shutoff', type=float, default=1e-8); p.add_argument('--out', required=True); p.add_argument('--submit', action='store_true')
a = p.parse_args(); C = td.C_0
med = getattr(td, json.load(open(a.medium))['type']).from_file(a.medium)
f = np.linspace(C / a.lmax, C / a.lmin, 101); f0 = f.mean(); df = (f.max() - f.min()) / 2
sz = a.d + 2 * 1.0 + 2 * 1.5
src = td.PlaneWave(center=(0, 0, a.d / 2 + 0.7), size=(td.inf, td.inf, 0), direction='-', pol_angle=0,
                   source_time=td.GaussianPulse(freq0=f0, fwidth=df))
mons = [td.FluxMonitor(center=(0, 0, a.d / 2 + 0.9), size=(td.inf, td.inf, 0), freqs=f, name='R', normal_dir='+'),
        td.FluxMonitor(center=(0, 0, -a.d / 2 - 0.5), size=(td.inf, td.inf, 0), freqs=f, name='T', normal_dir='-')]
sim = td.Simulation(size=(0.05, 0.05, sz), structures=[td.Structure(geometry=td.Box(size=(td.inf, td.inf, a.d)), medium=med)],
                    sources=[src], monitors=mons, run_time=2000 / df, shutoff=a.shutoff,
                    boundary_spec=td.BoundarySpec(x=td.Boundary.periodic(), y=td.Boundary.periodic(), z=td.Boundary.pml()),
                    grid_spec=td.GridSpec.auto(min_steps_per_wvl=15, wavelength=a.lmin))
# transfer matrix
n, k = med.nk_model(f); N = n + 1j * k; lam = C / f
r1 = (1 - N) / (1 + N); r2 = (N - 1) / (N + 1); t1 = 2 / (1 + N); t2 = 2 * N / (N + 1); ph = np.exp(2j * np.pi * N * a.d / lam)
r = (r1 + r2 * ph ** 2) / (1 + r1 * r2 * ph ** 2); t = t1 * t2 * ph / (1 + r1 * r2 * ph ** 2)
Rtm, Ttm = abs(r) ** 2, abs(t) ** 2
if not a.submit:
    import tidy3d.web as web
    tid = web.upload(sim, task_name=a.out.split('/')[-1]); print('estimated FlexCredits:', web.estimate_cost(tid))
else:
    import tidy3d.web as web
    d = web.run(sim, task_name=a.out.split('/')[-1], path=a.out + '.hdf5')
    R = np.abs(d['R'].flux.values); T = np.abs(d['T'].flux.values)
    np.savetxt(a.out + '.csv', np.c_[lam, R, T, Rtm, Ttm], delimiter=',', header='lam_um,R,T,R_tm,T_tm', comments='')
    for l in (0.45, 0.55, 0.58, 0.60, 0.61, 0.62):
        i = np.argmin(abs(lam - l)); print(f'{l*1000:.0f}: FDTD R {R[i]:.4f} T {T[i]:.4f} A {1-R[i]-T[i]:.4f} | TMM R {Rtm[i]:.4f} T {Ttm[i]:.4f} A {1-Rtm[i]-Ttm[i]:.4f}')
