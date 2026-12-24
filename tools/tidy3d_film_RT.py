#!/usr/bin/env python
"""Reflection / transmission of a sphere-packed film on a substrate with Tidy3D.

Tidy3D counterpart of meep_film_RT.py. The film is read from a GSD snapshot
(the last frame), and each particle becomes a dielectric sphere. The cell is
periodic in x and y and has PML in z. A broadband plane wave hits the film at
normal incidence, travelling in -z from the air side. The substrate fills
everything below the film.

Outputs, all normalised to the incident power:
  R, T                    total reflection and transmission (FluxMonitor)
  R_spec, T_spec          zero diffraction order (DiffractionMonitor)
  R_diff, T_diff          diffuse = total - specular
  A = 1 - R - T           absorption (zero for lossless media; a check value)

Cost control: without --submit the script builds and validates the
simulation, prints its size, and asks the server for a FlexCredit estimate.
The estimate uploads the geometry but spends no credits. With --offline it
does not contact the server at all. Only --submit runs the solver.

Examples
  # bare glass/air interface (expect R = 0.040, all specular)
  tidy3d_film_RT.py --bare --n-sub 1.5 --out optics/bare_glass
  # film, cost estimate only
  tidy3d_film_RT.py film.gsd --index A=1.59 --n-sub 1.5 --out optics/film
  # same, actually run
  tidy3d_film_RT.py film.gsd --index A=1.59 --n-sub 1.5 --out optics/film --submit
  # re-analyse a result that was already downloaded
  tidy3d_film_RT.py --from-hdf5 optics/film.hdf5 --out optics/film
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

C0_UM = 299792458e6  # speed of light in um/s (Tidy3D length unit is 1 um)


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("gsd", nargs="?", help="GSD file with the film (last frame is used)")
    p.add_argument("--frame", type=int, default=-1, help="GSD frame index (default: last)")
    p.add_argument("--unit", type=float, default=1.0,
                   help="micrometres per GSD length unit (default 1: GSD already in um)")
    p.add_argument("--centre", type=float, nargs=2, metavar=("X", "Y"), default=None,
                   help="centre of the lateral block to cut out, GSD units (default: box centre)")
    p.add_argument("--half", type=float, default=None,
                   help="half-width of the square block to cut out, GSD units "
                        "(default: use the whole periodic GSD box)")
    p.add_argument("--index", action="append", default=[], metavar="TYPE=n",
                   help="refractive index of particle type TYPE (repeatable); TYPE=PS gives dispersive polystyrene "
                        "(Sellmeier, Sultanova 2009: n^2-1 = 1.4435 l^2/(l^2-0.020216), l in um, as in meep_film_RT.py). "
                        "Types without an entry are left out. Default if none given: every type n=1.59")
    p.add_argument("--shutoff", type=float, default=1e-5,
                   help="field-decay shutoff (default 1e-5). Use ~1e-8 when most of the band is strongly absorbed but "
                        "part of it is not: the absorbed light decays fast and ends the run before the weakly "
                        "absorbed, long-lived light has left the film (seen as false absorption)")
    p.add_argument("--medium", default=None, metavar="FILE",
                   help="Tidy3D medium JSON used for every TYPE=PS sphere (overrides --dye), e.g. media/*.json from dye_fit.py")
    p.add_argument("--dye", type=float, default=0.0, metavar="KMAX",
                   help="add a Disperse-Red-1-like absorption band to dispersive PS (TYPE=PS): Gaussian in energy, "
                        "490 nm, FWHM ~430-560 nm, peak extinction coefficient KMAX (~0.01 per wt%% DR1); "
                        "see dye_fit.py")
    p.add_argument("--n-sub", type=float, default=1.5, help="substrate index (default 1.5)")
    p.add_argument("--n-env", type=float, default=1.0, help="index of the surrounding medium (default 1.0)")
    p.add_argument("--flip-z", action="store_true",
                   help="mirror the film in z before placing it on the substrate")
    p.add_argument("--pol", choices=["x", "y"], default="x",
                   help="E-field polarisation (default x). With --angle (incidence plane x-z): x = p, y = s")
    p.add_argument("--angle", type=float, default=0.0,
                   help="polar angle of incidence in degrees, in the x-z plane (default 0). Uses td.FixedAngleSpec, "
                        "so the angle is the same at all frequencies (periodic x/y boundaries)")
    p.add_argument("--lmin", type=float, default=0.4, help="shortest vacuum wavelength, um (default 0.4)")
    p.add_argument("--lmax", type=float, default=0.8, help="longest vacuum wavelength, um (default 0.8)")
    p.add_argument("--nfreq", type=int, default=101, help="number of frequencies (default 101)")
    p.add_argument("--steps-per-wvl", type=float, default=20,
                   help="minimum grid steps per wavelength in the material (default 20)")
    p.add_argument("--run-time-factor", type=float, default=50,
                   help="run_time = factor / bandwidth (default 50). Upper bound; the run stops when fields decay")
    p.add_argument("--voxels", default=None,
                   help="film from a voxel mask instead of a GSD: .npz with 'mask' (x, y, z bool; z = film normal) and "
                        "'voxel_nm'. Uses the first --index value (TYPE=n or TYPE=PS) for the solid phase; the lateral "
                        "cell is the mask size (periodic)")
    p.add_argument("--bare", action="store_true", help="no particles: bare substrate/environment interface")
    p.add_argument("--bare-size", type=float, default=0.2,
                   help="lateral cell size for --bare, um (default 0.2; any size gives the same answer)")
    p.add_argument("--field-wl", type=float, nargs="+", default=None, metavar="UM",
                   help="also record the 3-D electric near field (Ex, Ey, Ez) in the film at these vacuum wavelengths (um)")
    p.add_argument("--field-interval", type=int, default=2,
                   help="spatial down-sampling of the field monitor, in grid cells (default 2)")
    p.add_argument("--out", required=True, help="output prefix, e.g. optics/glass_sub4a_PS_x")
    p.add_argument("--task-name", default=None, help="Tidy3D task name (default: basename of --out)")
    p.add_argument("--plot", action="store_true", help="save xz/xy cross-sections of the structure")
    g = p.add_mutually_exclusive_group()
    g.add_argument("--submit", action="store_true", help="run on the Tidy3D cloud (spends credits)")
    g.add_argument("--offline", action="store_true", help="build and validate only, no server contact")
    g.add_argument("--from-hdf5", default=None, help="analyse an existing sim_data .hdf5 instead of running")
    a = p.parse_args(argv)
    if not (a.bare or a.gsd or a.from_hdf5 or a.voxels):
        p.error("give a GSD file, --voxels, --bare, or --from-hdf5")
    if a.lmin >= a.lmax:
        p.error("--lmin must be smaller than --lmax")
    return a


# ----------------------------------------------------------------------------- geometry

def read_film(a):
    """Return positions (N,3) and radii (N,) in um, per-sphere index, and the lateral cell size (Lx, Ly) in um."""
    import gsd.hoomd

    with gsd.hoomd.open(a.gsd, "r") as f:
        fr = f[a.frame]
    pos = np.asarray(fr.particles.position, dtype=float)
    diam = np.asarray(fr.particles.diameter, dtype=float)
    typeid = np.asarray(fr.particles.typeid, dtype=int)
    types = list(fr.particles.types)
    box = np.asarray(fr.configuration.box, dtype=float)  # Lx Ly Lz xy xz yz
    if np.any(np.abs(box[3:]) > 1e-12):
        sys.exit("triclinic GSD boxes are not supported")

    # index per type
    if a.index:
        n_of = {}
        for item in a.index:
            t, _, n = item.partition("=")
            if t not in types:
                sys.exit(f"--index: type {t!r} not in GSD types {types}")
            n_of[t] = -1.0 if n == "PS" else float(n)  # -1 marks dispersive PS
    else:
        n_of = {t: 1.59 for t in types}
    keep = np.array([types[i] in n_of for i in typeid])
    nidx = np.array([n_of.get(types[i], np.nan) for i in typeid])

    # lateral block
    if a.half is None:
        cx, cy = (0.0, 0.0) if a.centre is None else a.centre
        Lx, Ly = box[0], box[1]
        periodic_source = True
    else:
        cx, cy = (0.0, 0.0) if a.centre is None else a.centre
        Lx = Ly = 2 * a.half
        periodic_source = False

    # wrap into the cell around (cx, cy); with a GSD periodic box this is exact,
    # for a cut-out block it makes the block the repeat unit
    rel = pos[:, :2] - [cx, cy]
    if periodic_source:
        rel -= np.round(rel / [box[0], box[1]]) * [box[0], box[1]]
        inside = np.ones(len(pos), bool)
    else:
        inside = np.all(np.abs(rel) <= a.half, axis=1)  # centres inside the block
    sel = keep & inside
    xy = rel[sel]
    z = pos[sel, 2]
    r = 0.5 * diam[sel]
    n = nidx[sel]
    if a.flip_z:
        z = -z
    if len(z) == 0:
        sys.exit("no particles selected")

    u = a.unit
    xyz = np.column_stack([xy, z]) * u
    return xyz, r * u, n, (Lx * u, Ly * u), periodic_source


def periodic_images(xyz, r, n, Lx, Ly):
    """Add copies of spheres that cross the x/y cell faces so the periodic cell is filled consistently."""
    out_p, out_r, out_n = [xyz], [r], [n]
    for sx in (-1, 0, 1):
        for sy in (-1, 0, 1):
            if sx == 0 and sy == 0:
                continue
            shifted = xyz + [sx * Lx, sy * Ly, 0.0]
            hit = (np.abs(shifted[:, 0]) - r < Lx / 2) & (np.abs(shifted[:, 1]) - r < Ly / 2)
            out_p.append(shifted[hit]); out_r.append(r[hit]); out_n.append(n[hit])
    return np.concatenate(out_p), np.concatenate(out_r), np.concatenate(out_n)


def build_simulation(a):
    import tidy3d as td

    lmin, lmax = a.lmin, a.lmax
    fmin, fmax = C0_UM / lmax, C0_UM / lmin
    fc, df = 0.5 * (fmin + fmax), fmax - fmin
    freqs = np.linspace(fmin, fmax, a.nfreq)

    structures = []
    info = {}
    if a.bare:
        Lx = Ly = a.bare_size
        z_bot = z_top = 0.0
    elif a.voxels:
        vz = np.load(a.voxels); M = vz["mask"].astype(float); h = float(vz["voxel_nm"]) / 1000
        nx, ny, nz = M.shape; Lx, Ly = nx * h, ny * h; z_bot, z_top = 0.0, nz * h
        nval = a.index[0].partition("=")[2] if a.index else "1.59"
        if nval == "PS":
            sys.exit("--voxels with dispersive PS is not supported; give a number")
        eps = 1 + (float(nval) ** 2 - 1) * M
        coords = dict(x=(np.arange(nx) + 0.5) * h - Lx / 2, y=(np.arange(ny) + 0.5) * h - Ly / 2, z=(np.arange(nz) + 0.5) * h)
        med = td.CustomMedium(permittivity=td.SpatialDataArray(eps, coords=coords), interp_method="nearest")
        structures.append(td.Structure(geometry=td.Box(center=(0, 0, z_top / 2), size=(td.inf, td.inf, z_top)),
                                       medium=med, name="voxel_film"))
        info.update(voxel_mask=a.voxels, voxel_um=h, mask_shape=[nx, ny, nz], phi=float(M.mean()),
                    film_thickness_um=z_top)
    else:
        xyz, r, n, (Lx, Ly), _ = read_film(a)
        xyz, r, n = periodic_images(xyz, r, n, Lx, Ly)
        z_bot = float(np.min(xyz[:, 2] - r))
        xyz[:, 2] -= z_bot          # substrate surface at z = 0
        z_top = float(np.max(xyz[:, 2] + r))
        z_bot = 0.0
        for nval in np.unique(n):
            m = n == nval
            spheres = [td.Sphere(center=tuple(c), radius=float(rr)) for c, rr in zip(xyz[m], r[m])]
            if nval < 0 and a.medium:
                import json
                med = getattr(td, json.load(open(a.medium))["type"]).from_file(a.medium)
            elif nval < 0 and a.dye > 0:
                # PS + DR1-like dye band: Lorentz poles fitted by dye_fit.py (passive, Kramers-Kronig consistent)
                sys.path.insert(0, str(Path(__file__).resolve().parent))
                import dye_fit
                med = dye_fit.build(a.dye)
            else:
                med = (td.Sellmeier(coeffs=[(1.4435, 0.020216)], name="PS_Sultanova2009") if nval < 0
                       else td.Medium(permittivity=float(nval) ** 2))
            structures.append(td.Structure(geometry=td.GeometryGroup(geometries=spheres), medium=med,
                                           name="spheres_PS" if nval < 0 else f"spheres_n{nval:g}"))
        info.update(n_spheres_incl_images=int(len(r)), film_thickness_um=z_top,
                    mean_diameter_um=float(2 * r.mean()))

    # z layout (um): PML | substrate ... T | film | source | R ... | PML
    gap = 0.5 * lmax                       # free space between features
    z_t = z_bot - gap                      # transmission plane, inside substrate
    z_src = z_top + gap
    z_r = z_src + 0.25 * lmax              # reflection plane, above source
    z_lo = z_t - gap                       # cell bottom (PML starts here)
    z_hi = z_r + gap
    sz = z_hi - z_lo
    zc = 0.5 * (z_hi + z_lo)

    # substrate: half-space from z = 0 down through the PML
    big = 1e3 * lmax
    structures.insert(0, td.Structure(
        geometry=td.Box(center=(0, 0, z_bot - big / 2), size=(td.inf, td.inf, big)),
        medium=td.Medium(permittivity=a.n_sub ** 2), name="substrate"))

    extra = {}
    if a.angle:
        extra = dict(angle_theta=np.radians(a.angle), angle_phi=0.0, angular_spec=td.FixedAngleSpec())
    src = td.PlaneWave(center=(0, 0, z_src), size=(td.inf, td.inf, 0), direction="-",
                       pol_angle=0.0 if a.pol == "x" else np.pi / 2,
                       source_time=td.GaussianPulse(freq0=fc, fwidth=df / 2), **extra)
    plane = dict(size=(td.inf, td.inf, 0), freqs=freqs)
    monitors = [
        td.FluxMonitor(name="R", center=(0, 0, z_r), normal_dir="+", **plane),
        td.FluxMonitor(name="T", center=(0, 0, z_t), normal_dir="-", **plane),
        td.DiffractionMonitor(name="Rd", center=(0, 0, z_r), normal_dir="+", **plane),
        td.DiffractionMonitor(name="Td", center=(0, 0, z_t), normal_dir="-", **plane),
    ]
    if a.field_wl:
        zf0, zf1 = z_bot - 0.1, z_top + 0.3          # whole film plus a margin on both sides
        monitors.append(td.FieldMonitor(name="E3d", center=(0, 0, 0.5 * (zf0 + zf1)), size=(td.inf, td.inf, zf1 - zf0),
                                        freqs=[C0_UM / w for w in a.field_wl], fields=["Ex", "Ey", "Ez"],
                                        interval_space=(a.field_interval,) * 3))
        info.update(field_wl_um=list(a.field_wl), field_interval=a.field_interval)

    sim = td.Simulation(
        center=(0, 0, zc), size=(Lx, Ly, sz),
        medium=td.Medium(permittivity=a.n_env ** 2),
        structures=structures, sources=[src], monitors=monitors,
        boundary_spec=td.BoundarySpec(x=td.Boundary.periodic(), y=td.Boundary.periodic(),
                                      z=td.Boundary.pml()),
        grid_spec=td.GridSpec.auto(min_steps_per_wvl=a.steps_per_wvl, wavelength=lmin),
        # upper bound; the field-decay shutoff (1e-5) normally ends the run earlier
        run_time=a.run_time_factor / df,
        shutoff=a.shutoff,
    )
    info.update(cell_um=[Lx, Ly, sz], lmin_um=lmin, lmax_um=lmax, nfreq=a.nfreq,
                n_sub=a.n_sub, n_env=a.n_env, pol=a.pol, angle_deg=a.angle)
    return sim, info


# ----------------------------------------------------------------------------- analysis

def analyse(sim_data, out):
    f = sim_data["R"].flux.f.values
    lam = C0_UM / f
    R = np.asarray(sim_data["R"].flux.values)
    T = np.asarray(sim_data["T"].flux.values)

    def zero_order(name):
        pw = sim_data[name].power          # dims orders_x, orders_y, f; normalised to source power
        return np.asarray(pw.sel(orders_x=0, orders_y=0).values), np.asarray(pw.sum(("orders_x", "orders_y")).values)

    Rs, Rd_tot = zero_order("Rd")
    Ts, Td_tot = zero_order("Td")
    order = np.argsort(lam)
    cols = dict(wavelength_um=lam, R=R, T=T, R_spec=Rs, T_spec=Ts, R_diff=R - Rs, T_diff=T - Ts,
                A=1 - R - T, R_orders_sum=Rd_tot, T_orders_sum=Td_tot)
    data = np.column_stack([cols[k][order] for k in cols])
    path = Path(f"{out}_RT.csv")
    np.savetxt(path, data, delimiter=",", header=",".join(cols), comments="", fmt="%.6g")
    print(f"wrote {path}")
    i = order[len(order) // 2]
    print(f"at {lam[i]:.3f} um: R={R[i]:.4f} (spec {Rs[i]:.4f})  T={T[i]:.4f} (spec {Ts[i]:.4f})  "
          f"A={1 - R[i] - T[i]:+.4f}")
    print(f"mean over band: R={R.mean():.4f}  T={T.mean():.4f}  R_diff={np.mean(R - Rs):.4f}  "
          f"T_diff={np.mean(T - Ts):.4f}")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(6, 4))
        ax.plot(lam[order], R[order], label="R")
        ax.plot(lam[order], Rs[order], "--", label="R specular")
        ax.plot(lam[order], T[order], label="T")
        ax.plot(lam[order], Ts[order], "--", label="T specular")
        ax.set_xlabel("wavelength (µm)"); ax.set_ylabel("fraction of incident power")
        ax.set_ylim(0, 1); ax.legend(frameon=False)
        fig.tight_layout(); fig.savefig(f"{out}_RT.png", dpi=150)
        print(f"wrote {out}_RT.png")
    except Exception as e:  # plotting is optional
        print("plot skipped:", e)


# ----------------------------------------------------------------------------- main

def main(argv=None):
    a = parse_args(argv)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)

    import tidy3d as td

    if a.from_hdf5:
        analyse(td.SimulationData.from_file(a.from_hdf5), a.out)
        return

    sim, info = build_simulation(a)
    sim.validate_pre_upload()
    info.update(grid_cells=int(sim.num_cells), time_steps_max=int(sim.num_time_steps),
                run_time_s=float(sim.run_time))
    sim.to_file(f"{a.out}_sim.json")
    Path(f"{a.out}_info.json").write_text(json.dumps(info, indent=1))
    print(json.dumps(info, indent=1))
    print(f"wrote {a.out}_sim.json and {a.out}_info.json")

    if a.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))
        sim.plot(y=0, ax=ax1)
        zc = info.get("film_thickness_um", 0) / 2
        sim.plot(z=zc, ax=ax2)
        fig.tight_layout(); fig.savefig(f"{a.out}_geometry.png", dpi=150)
        print(f"wrote {a.out}_geometry.png")

    if a.offline:
        print("offline: not contacting the server")
        return

    import tidy3d.web as web

    task = a.task_name or Path(a.out).name
    job = web.Job(simulation=sim, task_name=task, verbose=True)
    cost = job.estimate_cost()
    print(f"estimated FlexCredits: {cost}")
    if not a.submit:
        print("not submitted (add --submit to run; the uploaded draft task can be deleted on the web UI)")
        return
    sim_data = job.run(path=f"{a.out}.hdf5")
    print("real FlexCredits:", web.real_cost(job.task_id))
    analyse(sim_data, a.out)


if __name__ == "__main__":
    main()
