#!/usr/bin/env python
"""Drying of a PACS partner-locked film (PS spheres + bridging partners), same physics as the dry stage of
uv_lock/uvlock.py, extended to partners:
  - every partner-PS contact present after the lock (surface gap < h_bond, default 20 nm as in lock_analyse.py) becomes a
    permanent bond: harmonic spring on the surface gap, rest length contracting to the dry gap g_dry
    (partners are glued in place as the brushes collapse);
  - all pairs (PS-PS, PS-partner, partner-partner): hard wall at the collapsed dry gap g_dry and capillary attraction
    -eps_cap (1 - h/h_cap)^2 for h < h_cap;
  - electrostatics off (no solvent), brushes collapsed (no Alexander-de Gennes term);
  - box free to shrink along z only (film clamped laterally by the substrate), MonteCarloAnisotropicBarostat ~0 pressure.
Writes dry.gsd (all particles) and prints box, phi, film shrinkage and contact statistics.

  python dry_partner.py locked_final_frame.gsd outdir [--g-dry 12] [--eps-cap 20] [--h-cap 30] [--kb 5] [--steps 200000]
"""
import argparse
import math
import os
import sys
import time

import gsd.hoomd
import numpy as np
import openmm as mm
from openmm import unit as u
from scipy.spatial import cKDTree

KT = 2.4777  # kJ/mol at 298 K


def gaps(p, r, L, rc, idx_a=None):
    t = cKDTree(p % L, boxsize=L)
    pr = t.query_pairs(rc, output_type="ndarray")
    d = p[pr[:, 1]] - p[pr[:, 0]]
    d -= L * np.round(d / L)
    return pr, np.linalg.norm(d, axis=1) - r[pr].sum(1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("start")
    ap.add_argument("outdir")
    ap.add_argument("--h-bond", type=float, default=20.0)
    ap.add_argument("--g-dry", type=float, default=12.0, help="contact gap of collapsed dry brushes (nm)")
    ap.add_argument("--kwall", type=float, default=500.0)
    ap.add_argument("--eps-cap", type=float, default=20.0)
    ap.add_argument("--h-cap", type=float, default=30.0)
    ap.add_argument("--kb", type=float, default=5.0)
    ap.add_argument("--steps", type=int, default=200000)
    ap.add_argument("--dt", type=float, default=0.008)
    ap.add_argument("--gamma", type=float, default=1.0)
    ap.add_argument("--platform", default="OpenCL")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    f = gsd.hoomd.open(a.start)[-1]
    L = np.asarray(f.configuration.box[:3], float)
    p = (np.asarray(f.particles.position, float) + L / 2) % L
    r = np.asarray(f.particles.diameter, float) / 2
    m = np.asarray(f.particles.mass, float)
    t = np.array([f.particles.types[i] for i in f.particles.typeid])
    ps = np.char.startswith(t.astype(str), "L")
    t0 = time.time()
    # bonds: partner-PS contacts after the lock
    pr, g = gaps(p, r, L, 2 * r.max() + a.h_bond)
    mixed = ps[pr[:, 0]] != ps[pr[:, 1]]
    sel = mixed & (g < a.h_bond)
    bonds = pr[sel]
    print(f"N {len(p)} ({ps.sum()} PS, {(~ps).sum()} partners); {len(bonds)} partner-PS bonds", flush=True)
    s = mm.System()
    s.setDefaultPeriodicBoxVectors(mm.Vec3(L[0], 0, 0), mm.Vec3(0, L[1], 0), mm.Vec3(0, 0, L[2]))
    for mi in m:
        s.addParticle(mi)
    hc = mm.CustomNonbondedForce("kw * step(gd - h) * (gd - h)^2 - ec * step(hcap - h) * (1.0 - h / hcap)^2; h = r - radius1 - radius2")
    hc.addGlobalParameter("kw", a.kwall * KT)
    hc.addGlobalParameter("gd", a.g_dry)
    hc.addGlobalParameter("ec", a.eps_cap * KT)
    hc.addGlobalParameter("hcap", a.h_cap)
    hc.addPerParticleParameter("radius")
    for ri in r:
        hc.addParticle([ri])
    hc.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
    hc.setCutoffDistance(2 * r.max() + a.h_cap + 1)
    s.addForce(hc)
    bf = mm.CustomBondForce("0.5 * kb * (r - rs - h0)^2")
    bf.addGlobalParameter("kb", a.kb * KT)
    bf.addPerBondParameter("rs")
    bf.addPerBondParameter("h0")
    bf.setUsesPeriodicBoundaryConditions(True)
    for i, j in bonds:
        bf.addBond(int(i), int(j), [r[i] + r[j], a.g_dry])
    s.addForce(bf)
    s.addForce(mm.MonteCarloAnisotropicBarostat(mm.Vec3(1, 1, 1) * 1e-5 * u.bar, 298 * u.kelvin, False, False, True, 25))
    # remove overlaps with the dry wall first
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
    import make_mrj as M
    p, *_ = M.fire(p % L, r + a.g_dry / 2, L, r.max() + a.g_dry / 2, maxit=50000)
    p %= L
    integ = mm.LangevinMiddleIntegrator(298 * u.kelvin, a.gamma / u.picosecond, a.dt * u.picosecond)
    ctx = mm.Context(s, integ, mm.Platform.getPlatformByName(a.platform))
    ctx.setPositions(p)
    ctx.setVelocitiesToTemperature(298 * u.kelvin, 7)
    step = a.steps // 5
    for k in range(0, a.steps, step):
        integ.step(step)
        st = ctx.getState(getEnergy=True)
        Lz = st.getPeriodicBoxVectors()[2][2].value_in_unit(u.nanometer)
        print(f"dry step {k + step}: E/N {st.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole) / len(p) / KT:.2f} kT, "
              f"Lz {Lz:.1f} nm ({100 * (1 - Lz / L[2]):.1f} % shrinkage), {time.time() - t0:.0f} s", flush=True)
    st = ctx.getState(getPositions=True)
    box = st.getPeriodicBoxVectors()
    L2 = np.array([box[i][i].value_in_unit(u.nanometer) for i in range(3)])
    p2 = st.getPositions(asNumpy=True).value_in_unit(u.nanometer) % L2
    fo = gsd.hoomd.Frame()
    fo.configuration.box = [*L2, 0, 0, 0]
    fo.particles.N = len(p2)
    fo.particles.types = f.particles.types
    fo.particles.typeid = f.particles.typeid
    fo.particles.position = (p2 - L2 / 2).astype(np.float32)
    for k in ("diameter", "charge", "mass"):
        setattr(fo.particles, k, np.asarray(getattr(f.particles, k)))
    with gsd.hoomd.open(os.path.join(a.outdir, "dry.gsd"), "w") as o:
        o.append(fo)
    phi = (4 / 3 * np.pi * r[ps] ** 3).sum() / L2.prod()
    pr2, g2 = gaps(p2, r, L2, 2 * r.max() + 40)
    pp = ps[pr2[:, 0]] & ps[pr2[:, 1]]
    print(f"dry: box {L2.round(1)}, z shrinkage {100 * (1 - L2[2] / L[2]):.1f} %, phi_PS {phi:.3f}, "
          f"PS-PS contacts (gap < {a.g_dry + 2:.0f} nm) per PS {2 * (pp & (g2 < a.g_dry + 2)).sum() / ps.sum():.2f}", flush=True)


if __name__ == "__main__":
    main()
