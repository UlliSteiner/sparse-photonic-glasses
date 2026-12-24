#!/usr/bin/env python
"""Normal-incidence R/T of a sphere film on a glass substrate, with specular/diffuse separation.

Geometry (after --flip-z the substrate side of the film faces +z):
    +z  PML | glass (n_sub) | source | R monitor | film (spheres in background n_bg) | T monitor | PML  -z
The glass half-space starts at the bottom of the lowest template sphere (the substrate surface,
detected as the extreme sphere surface on the substrate side, or given with --z-sub). Light is
incident from the glass.

Normalisation: an all-glass cell gives the incident flux and the incident zero-order coefficient.
Totals: R = reflected flux / incident, T = transmitted flux / incident.
Specular (zero diffraction order, both polarisations summed) from the laterally averaged DFT
fields on the monitor planes: a plane wave in index n carries power ~ n |<E_perp>|^2, so
T0 = n_bg |<E_t>|^2 / (n_sub |<E_inc>|^2) and R0 = |<E - E_inc>|^2 / |<E_inc>|^2 at the R plane
(both in glass). Diffuse = total - specular.
Lateral boundaries are periodic (the cut-out block is repeated).

Usage (meep env):
  python meep_film_RT.py film.gsd --centre 0 0 -1350 --half 2 2 0.8 --index T98=1.59 ... --flip-z --pol x -o out
"""
import argparse
import json

import gsd.hoomd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import meep as mp
import numpy as np


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("gsd", nargs="?")
    ap.add_argument("-f", "--frame", type=int, default=-1)
    ap.add_argument("--centre", type=float, nargs=3, help="block centre (nm)")
    ap.add_argument("--half", type=float, nargs=3, help="block half-widths (um)")
    ap.add_argument("--voxels", default=None,
                    help="film from a voxel mask instead of a GSD: .npz with 'mask' (x, y, z bool; z = film normal) and 'voxel_nm'. "
                         "The solid gets the first --index value (TYPE=n, non-dispersive); the block is the whole mask "
                         "(lateral cell = mask size, so a non-periodic mask has seams). Meep MaterialGrid, linear interpolation.")
    ap.add_argument("--index", nargs="+", required=True,
                    help="TYPE=n for each type to keep; TYPE=PS uses dispersive polystyrene (Sellmeier, Sultanova 2009)")
    ap.add_argument("--scale", type=float, default=1.0,
                    help="scale positions (about --centre) and radii by this factor; give --half in scaled units")
    ap.add_argument("--kappa", type=float, default=0.0,
                    help="extinction coefficient k of the spheres (absorber, e.g. carbon black), exact at the centre "
                         "frequency (Meep D-conductivity, k ~ wavelength across the band)")
    ap.add_argument("--n-bg", type=float, default=1.0)
    ap.add_argument("--n-fill", type=float, default=None,
                    help="fill the film layer (substrate surface to lowest sphere bottom) with this index: infiltration, "
                         "or with --index TYPE=1.0 an inverse structure (air spheres in a matrix)")
    ap.add_argument("--n-sub", type=float, default=1.5, help="substrate index (1.0: no substrate)")
    ap.add_argument("--n-back", type=float, default=None,
                    help="index of the half-space behind the film (from the far film surface to the T side); with "
                         "--n-sub 1.0 this models light incident from air onto a film on a non-reflecting black backing "
                         "of this index (transmitted light is absorbed in the PML). T_spec is not calibrated for it. "
                         "Validated Dec 2026 after a fix (flat air/1.26 and air/1.5 give Fresnel R; R + T = 1 with a sphere).")
    ap.add_argument("--z-sub", type=float, default=None, help="substrate surface z in um, cell coords (default: auto)")
    ap.add_argument("--flip-z", action="store_true")
    ap.add_argument("--pbc-images", action="store_true",
                    help="laterally periodic structure whose period equals the block (x, y): also draw the periodic "
                         "images of spheres that cross the side faces (no seams)")
    ap.add_argument("--pol", choices=["x", "y"], default="x")
    ap.add_argument("--lmin", type=float, default=0.4)
    ap.add_argument("--lmax", type=float, default=1.0)
    ap.add_argument("--nfreq", type=int, default=120)
    ap.add_argument("--res", type=int, default=40)
    ap.add_argument("--tmax", type=float, default=None,
                    help="also stop each run at this Meep time (default: decay criterion only)")
    ap.add_argument("-o", "--out", default="film_RT")
    a = ap.parse_args()

    index = {kv.split("=")[0]: (kv.split("=")[1] if kv.split("=")[1] == "PS" else float(kv.split("=")[1])) for kv in a.index}
    vox = None
    if a.voxels:
        vz = np.load(a.voxels)
        vox = vz["mask"].astype(float)
        if a.flip_z:
            vox = vox[:, :, ::-1]
        h = float(vz["voxel_nm"]) / 1000
        sx, sy, tz = np.array(vox.shape) * h
        half = np.array([sx, sy, tz]) / 2
        pos = np.array([[0.0, 0.0, -tz / 2], [0.0, 0.0, tz / 2]]); rad = np.zeros(2); types = np.array(["_", "_"])
        print(f"voxel film {vox.shape} at {h * 1000:.1f} nm, phi {vox.mean():.3f}")
    else:
        pos, rad, types, sx, sy, tz, half = load_gsd_block(a, index)
    # (geometry below uses pos/rad only for the film's z extent when --voxels is given)
    z_sub = a.z_sub if a.z_sub is not None else float(np.max(pos[:, 2] + rad))
    return run(a, index, pos, rad, types, sx, sy, tz, half, z_sub, vox)


def load_gsd_block(a, index):
    f = gsd.hoomd.open(a.gsd)[a.frame]
    pos = np.asarray(f.particles.position, float) / 1000 - np.asarray(a.centre) / 1000
    rad = np.asarray(f.particles.diameter, float) / 2000
    types = np.array([f.particles.types[i] for i in f.particles.typeid])
    pos *= a.scale
    rad *= a.scale
    half = np.asarray(a.half)
    sel = np.all(np.abs(pos) < half, axis=1) & np.isin(types, list(index))
    pos, rad, types = pos[sel], rad[sel], types[sel]
    if a.flip_z:
        pos[:, 2] *= -1
    sx, sy, tz = 2 * half
    if a.pbc_images:
        imgs = []
        for dx in (-sx, 0, sx):
            for dy in (-sy, 0, sy):
                if dx == 0 and dy == 0:
                    continue
                q = pos + np.array([dx, dy, 0])
                near = (np.abs(q[:, 0]) < sx / 2 + rad) & (np.abs(q[:, 1]) < sy / 2 + rad)
                imgs.append((q[near], rad[near], types[near]))
        n0 = len(rad)
        pos = np.vstack([pos] + [i[0] for i in imgs])
        rad = np.concatenate([rad] + [i[1] for i in imgs])
        types = np.concatenate([types] + [i[2] for i in imgs])
        print(f"periodic images: {len(rad) - n0} added to {n0} spheres")
    return pos, rad, types, sx, sy, tz, half


def run(a, index, pos, rad, types, sx, sy, tz, half, z_sub, vox):
    dpml, gap = 0.5, 0.5
    z_top = z_sub + gap + 0.2           # source plane (in glass)
    z_bot = -half[2] - gap              # T monitor (in background)
    sz = (z_top + 0.1 + dpml) - (z_bot - 0.1 - dpml)
    zc = ((z_top + 0.1 + dpml) + (z_bot - 0.1 - dpml)) / 2
    shift = -zc                         # cell coordinates are centred at 0
    src_z, refl_z, tran_z = z_top + shift, z_top - 0.1 + shift, z_bot + shift
    fmin, fmax = 1 / a.lmax, 1 / a.lmin
    fcen, df = (fmin + fmax) / 2, fmax - fmin
    comp = mp.Ex if a.pol == "x" else mp.Ey
    glass = mp.Medium(index=a.n_sub)
    bg = mp.Medium(index=a.n_bg)
    print(f"block {sx:.2f} x {sy:.2f} x {tz:.2f} um, {len(rad)} spheres, substrate surface z = {z_sub:.3f} um, "
          f"cell z {sz:.2f} um, pol {a.pol}")

    def sim_for(geometry, default, sx=sx, sy=sy):
        src = [mp.Source(mp.GaussianSource(fcen, fwidth=df), component=comp,
                         center=mp.Vector3(0, 0, src_z), size=mp.Vector3(sx, sy, 0))]
        sim = mp.Simulation(cell_size=mp.Vector3(sx, sy, sz), geometry=geometry, sources=src,
                            boundary_layers=[mp.PML(dpml, direction=mp.Z)], k_point=mp.Vector3(),
                            resolution=a.res, default_material=default)
        rf = sim.add_flux(fcen, df, a.nfreq, mp.FluxRegion(center=mp.Vector3(0, 0, refl_z), size=mp.Vector3(sx, sy, 0)))
        tf = sim.add_flux(fcen, df, a.nfreq, mp.FluxRegion(center=mp.Vector3(0, 0, tran_z), size=mp.Vector3(sx, sy, 0)))
        sim._dr = sim.add_dft_fields([mp.Ex, mp.Ey], fcen, df, a.nfreq, center=mp.Vector3(0, 0, refl_z), size=mp.Vector3(sx, sy, 0))
        sim._dt = sim.add_dft_fields([mp.Ex, mp.Ey], fcen, df, a.nfreq, center=mp.Vector3(0, 0, tran_z), size=mp.Vector3(sx, sy, 0))
        return sim, rf, tf

    def mean_E(sim, dft):
        """laterally averaged (Ex, Ey) per frequency, shape (nfreq, 2)"""
        return np.array([[np.mean(sim.get_dft_array(dft, c, k)) for c in (mp.Ex, mp.Ey)] for k in range(a.nfreq)])

    def stop():
        """field decay to 1e-6 at the T plane; with --tmax also stop at that absolute time (a static residue of the
        pulse's DC component can hold the decay ratio just above 1e-6 in some cells; it carries no optical-frequency flux)"""
        dec = mp.stop_when_fields_decayed(20, comp, mp.Vector3(0, 0, tran_z), 1e-6)
        if a.tmax is None:
            return dec
        def cond(sim):
            if dec(sim):
                return True
            if sim.meep_time() > a.tmax:
                print(f"stopped at the time cap t = {sim.meep_time():.1f} (--tmax)")
                return True
            return False
        return cond

    # 0) calibration of the specular-transmission scale on a small flat glass/air cell (plane waves only):
    #    cal = T_flat / (|<E_t>|^2 / |<E_inc>|^2), absorbing the discrete impedance of glass vs background
    flat_geo = lambda sx_, sy_: [mp.Block(size=mp.Vector3(mp.inf, mp.inf, (z_top + 0.1 + dpml) - z_sub),
                                          center=mp.Vector3(0, 0, (z_sub + z_top + 0.1 + dpml) / 2 + shift), material=glass)]
    sim, rf, tf = sim_for([], glass, 0.3, 0.3); sim.run(until_after_sources=stop())
    c_inc = np.array(mp.get_fluxes(tf)); c_E = np.sum(np.abs(mean_E(sim, sim._dt)) ** 2, 1); sim.reset_meep()
    sim, rf, tf = sim_for(flat_geo(0.3, 0.3), bg, 0.3, 0.3); sim.run(until_after_sources=stop())
    cal = (np.array(mp.get_fluxes(tf)) / c_inc) / (np.sum(np.abs(mean_E(sim, sim._dt)) ** 2, 1) / c_E); sim.reset_meep()

    # 1) normalisation: all glass
    sim, rf, tf = sim_for([], glass)
    sim.run(until_after_sources=stop())
    inc_r = sim.get_flux_data(rf)
    inc = np.array(mp.get_fluxes(tf))
    Einc_t, Einc_r = mean_E(sim, sim._dt), mean_E(sim, sim._dr)
    inc0 = np.sum(np.abs(Einc_t) ** 2, 1)
    freqs = np.array(mp.get_flux_freqs(tf))
    sim.reset_meep()

    # 2) film on substrate
    geo = flat_geo(sx, sy)
    if a.n_fill is not None:
        z_fb = float(np.min(pos[:, 2] - rad))
        geo.append(mp.Block(size=mp.Vector3(mp.inf, mp.inf, z_sub - z_fb), center=mp.Vector3(0, 0, (z_sub + z_fb) / 2 + shift),
                            material=mp.Medium(index=a.n_fill)))
        print(f"fill layer n = {a.n_fill}, {z_sub - z_fb:.3f} um thick")
    # PS: n^2 - 1 = 1.4435 lam^2 / (lam^2 - 0.020216) (lam in um), i.e. one Lorentzian with f0 = 1/sqrt(0.020216)
    ps = mp.Medium(epsilon=1.0, E_susceptibilities=[mp.LorentzianSusceptibility(frequency=1 / np.sqrt(0.020216), gamma=0,
                                                                                sigma=1.4435)])
    if a.n_back is not None:
        z_fb = float(np.min(pos[:, 2] - rad))
        # end exactly at the cell bottom: Meep wraps geometry periodically in z too, so a block that overhangs the
        # cell reappears at the top (source/PML) - that was the cause of the R + T ~ 0.7 failure (fixed Dec 2026)
        z_end = z_bot - 0.1 - dpml
        geo.append(mp.Block(size=mp.Vector3(mp.inf, mp.inf, z_fb - z_end), center=mp.Vector3(0, 0, (z_fb + z_end) / 2 + shift),
                            material=mp.Medium(index=a.n_back)))
        print(f"back half-space n = {a.n_back} from z = {z_fb:.3f} um")
    mats = {t: ps if n == "PS" else
            (mp.Medium(index=n, D_conductivity=4 * np.pi * fcen * a.kappa / n) if a.kappa > 0 else mp.Medium(index=n))
            for t, n in index.items()}
    if vox is not None:
        n_s = next(iter(index.values()))
        mg = mp.MaterialGrid(mp.Vector3(*vox.shape), bg, mp.Medium(index=float(n_s)), weights=vox)
        geo.append(mp.Block(center=mp.Vector3(0, 0, shift), size=mp.Vector3(sx, sy, tz), material=mg))
    else:
        geo += [mp.Sphere(radius=r, center=mp.Vector3(x, y, z + shift), material=mats[t])
                for (x, y, z), r, t in zip(pos, rad, types)]
    sim, rf, tf = sim_for(geo, bg)
    sim.load_minus_flux_data(rf, inc_r)
    sim.run(until_after_sources=stop())
    R = -np.array(mp.get_fluxes(rf)) / inc
    T = np.array(mp.get_fluxes(tf)) / inc
    R0 = np.sum(np.abs(mean_E(sim, sim._dr) - Einc_r) ** 2, 1) / np.sum(np.abs(Einc_r) ** 2, 1)
    T0 = cal * np.sum(np.abs(mean_E(sim, sim._dt)) ** 2, 1) / inc0

    lam = 1 / freqs
    np.savez(a.out + ".npz", wavelength_um=lam, R=R, T=T, R_spec=R0, T_spec=T0, freqs=freqs)
    json.dump(dict(args=vars(a), n_spheres=int(len(rad)), z_sub=z_sub), open(a.out + ".json", "w"), indent=1)
    fig, ax = plt.subplots(figsize=(6.5, 4))
    ax.plot(lam * 1000, R, "C0", label="R total")
    ax.plot(lam * 1000, R0, "C0--", label="R specular")
    ax.plot(lam * 1000, T, "C3", label="T total")
    ax.plot(lam * 1000, T0, "C3--", label="T specular")
    ax.plot(lam * 1000, R + T, "k:", lw=0.8, label="R + T")
    ax.set_xlabel("wavelength (nm)"); ax.set_ylim(0, 1.05); ax.legend(fontsize=8)
    ax.set_title(f"{a.out}: pol {a.pol}, substrate n = {a.n_sub}", fontsize=9)
    fig.tight_layout(); fig.savefig(a.out + ".png", dpi=130)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
