#!/usr/bin/env python
"""UV-crosslinkable brushes (acrylic end groups) as a lock for a PS charged liquid, then salt and drying tests.

Potentials copied from PACSim (colloids/colloid_potentials_algebraic.py), harmonic radius average:
  steric  (Alexander-de Gennes, brush L, sigma):   step(2L-h) * pref * R_h * L^2 * (28((2L/h)^.25-1) + 20/11(1-(h/2L)^2.75) + 12(h/2L-1))
  electrostatic:  2 pi eps eps0 R_h psi1 psi2 ln(1 + exp(-h/lambda))
UV lock: every pair with brush overlap (h < h_lock, default 2L) gets a permanent crosslink, modelled as a harmonic
spring on the surface gap, U = 0.5 kb (h - h0)^2 with h0 = gap at the moment of irradiation.

Stages (each writes a GSD):
  lock   : crosslink, continue in the same solvent (lambda as start)      -> lock.gsd
  salt   : electrostatics off (screened), brush + crosslinks              -> salt.gsd
  dry    : brushes collapsed: hard wall at gap g_dry, crosslink rest length -> g_dry, capillary attraction
           -eps_cap (1 - h/h_cap)^2 for h < h_cap; box free to shrink along z only (film clamped by the substrate),
           via MonteCarloAnisotropicBarostat at ~0 pressure                -> dry.gsd

  python uvlock.py start.gsd outdir [--kb 5] [--h-lock 20] [--g-dry 6] [--eps-cap 20]
"""
import argparse
import math
import os
import time

import gsd.hoomd
import numpy as np
import openmm as mm
from openmm import unit as u
from scipy.spatial import cKDTree

KT = 2.4777  # kJ/mol at 298 K


def load(fn):
    f = gsd.hoomd.open(fn)[-1]
    L = np.asarray(f.configuration.box[:3], float)
    keep = np.array([f.particles.types[t].startswith("L") for t in f.particles.typeid])
    p = (np.asarray(f.particles.position, float)[keep] + L / 2) % L
    r = np.asarray(f.particles.diameter, float)[keep] / 2
    m = np.asarray(f.particles.mass, float)[keep]
    q = np.asarray(f.particles.charge, float)[keep]
    tid = np.asarray(f.particles.typeid)[keep]
    return f, p, r, m, q, tid, L


def write(fn, f0, p, L, keepmask_types=None):
    f = gsd.hoomd.Frame()
    f.configuration.box = [*L, 0, 0, 0]
    f.particles.N = len(p)
    f.particles.types = f0["types"]
    f.particles.typeid = f0["typeid"]
    f.particles.position = (((p % L) - L / 2)).astype(np.float32)
    f.particles.diameter = f0["diameter"]
    f.particles.charge = f0["charge"]
    f.particles.mass = f0["mass"]
    with gsd.hoomd.open(fn, "w") as o:
        o.append(f)


def system(p, r, m, q, L, a, stage, bonds, h0):
    s = mm.System()
    s.setDefaultPeriodicBoxVectors(mm.Vec3(L[0], 0, 0), mm.Vec3(0, L[1], 0), mm.Vec3(0, 0, L[2]))
    for mi in m:
        s.addParticle(mi)
    rmax = r.max()
    if stage in ("lock", "salt"):
        st = mm.CustomNonbondedForce(
            "step(two_l - h) * pref * rh * bl * bl * (28.0 * ((two_l / h)^0.25 - 1.0) + 20.0 / 11.0 * (1.0 - (h / two_l)^2.75)"
            " + 12.0 * (h / two_l - 1.0)); rh = 2.0 / (1.0 / radius1 + 1.0 / radius2); h = r - radius1 - radius2; two_l = 2.0 * bl")
        st.addGlobalParameter("pref", KT * 16.0 * math.pi * a.sigma ** 1.5 / 35.0)
        st.addGlobalParameter("bl", a.brush)
        st.addPerParticleParameter("radius")
        for ri in r:
            st.addParticle([ri])
        st.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
        st.setCutoffDistance(2 * rmax + 2 * a.brush)
        st.setForceGroup(1)
        s.addForce(st)
    if stage == "lock":
        el = mm.CustomNonbondedForce(
            "pre * rh * psi1 * psi2 * log(1.0 + exp(-h / lam)); rh = 2.0 / (1.0 / radius1 + 1.0 / radius2); h = r - radius1 - radius2")
        # 2 pi eps0 eps_r N_A in kJ/mol/(nm mV^2)
        pre = 2 * math.pi * 8.8541878128e-12 * 80.0 * 6.02214076e23 * 1e-9 * 1e-6 / 1e3
        el.addGlobalParameter("pre", pre)
        el.addGlobalParameter("lam", a.debye)
        el.addPerParticleParameter("radius")
        el.addPerParticleParameter("psi")
        for ri, qi in zip(r, q):
            el.addParticle([ri, qi])
        el.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
        el.setCutoffDistance(2 * rmax + 6 * a.debye)
        el.setUseSwitchingFunction(True)
        el.setSwitchingDistance(2 * rmax + 5 * a.debye)
        el.setForceGroup(2)
        s.addForce(el)
    if stage == "dry":
        hc = mm.CustomNonbondedForce(
            "kw * step(gd - h) * (gd - h)^2 - ec * step(hcap - h) * (1.0 - h / hcap)^2; h = r - radius1 - radius2")
        hc.addGlobalParameter("kw", a.kwall * KT)
        hc.addGlobalParameter("gd", a.g_dry)
        hc.addGlobalParameter("ec", a.eps_cap * KT)
        hc.addGlobalParameter("hcap", a.h_cap)
        hc.addPerParticleParameter("radius")
        for ri in r:
            hc.addParticle([ri])
        hc.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
        hc.setCutoffDistance(2 * rmax + a.h_cap + 1)
        hc.setForceGroup(3)
        s.addForce(hc)
    if len(bonds):
        bf = mm.CustomBondForce("0.5 * kb * (r - rs - h0)^2")
        bf.addGlobalParameter("kb", a.kb * KT)
        bf.addPerBondParameter("rs")
        bf.addPerBondParameter("h0")
        bf.setUsesPeriodicBoundaryConditions(True)
        for (i, j), hh in zip(bonds, h0):
            bf.addBond(int(i), int(j), [r[i] + r[j], hh])
        s.addForce(bf)
    if stage == "dry":
        s.addForce(mm.MonteCarloAnisotropicBarostat(mm.Vec3(1, 1, 1) * 1e-5 * u.bar, 298 * u.kelvin, False, False, True, 25))
    return s


def run(s, p, nsteps, a, label, t0, nrep=5):
    dt = a.dt_dry if label == 'dry' else (0.01 if label == 'equil' else a.dt)
    integ = mm.LangevinMiddleIntegrator(298 * u.kelvin, a.gamma / u.picosecond, dt * u.picosecond)
    plat = mm.Platform.getPlatformByName(a.platform)
    ctx = mm.Context(s, integ, plat)
    ctx.setPositions(p)
    ctx.setVelocitiesToTemperature(298 * u.kelvin, 7)
    step = max(1, nsteps // nrep)
    for k in range(0, nsteps, step):
        integ.step(min(step, nsteps - k))
        st = ctx.getState(getEnergy=True)
        Lz = st.getPeriodicBoxVectors()[2][2].value_in_unit(u.nanometer)
        print(f"{label} step {k + step}: E/N {st.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole) / len(p) / KT:.2f} kT, "
              f"Lz {Lz:.1f} nm, {time.time() - t0:.0f} s", flush=True)
    st = ctx.getState(getPositions=True)
    box = st.getPeriodicBoxVectors()
    L = np.array([box[0][0].value_in_unit(u.nanometer), box[1][1].value_in_unit(u.nanometer), box[2][2].value_in_unit(u.nanometer)])
    return st.getPositions(asNumpy=True).value_in_unit(u.nanometer), L


def gaps(p, r, L, rc):
    t = cKDTree(p % L, boxsize=L)
    pr = t.query_pairs(rc, output_type="ndarray")
    d = p[pr[:, 1]] - p[pr[:, 0]]
    d -= L * np.round(d / L)
    return pr, np.linalg.norm(d, axis=1) - r[pr].sum(1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("start")
    ap.add_argument("outdir")
    ap.add_argument("--brush", type=float, default=10.0)
    ap.add_argument("--sigma", type=float, default=0.09)
    ap.add_argument("--debye", type=float, default=30.0)
    ap.add_argument("--h-lock", type=float, default=20.0, help="crosslink pairs with surface gap below this (nm)")
    ap.add_argument("--kb", type=float, default=5.0, help="crosslink spring (kT/nm^2)")
    ap.add_argument("--g-dry", type=float, default=6.0, help="contact gap of collapsed dry brushes (nm)")
    ap.add_argument("--kwall", type=float, default=500.0, help="dry hard-wall stiffness (kT/nm^2)")
    ap.add_argument("--eps-cap", type=float, default=20.0, help="capillary attraction at contact (kT)")
    ap.add_argument("--h-cap", type=float, default=30.0, help="range of capillary attraction (nm)")
    ap.add_argument("--steps", type=int, nargs=3, default=[20000, 60000, 200000], help="lock salt dry")
    ap.add_argument("--equil", type=int, default=0, help="MD steps in solvent (brush + electrostatics) before the UV lock")
    ap.add_argument("--gamma", type=float, default=1.0)
    ap.add_argument("--dt", type=float, default=0.03)
    ap.add_argument("--dt-dry", type=float, default=0.008)
    ap.add_argument("--platform", default="OpenCL")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    f, p, r, m, q, tid, L = load(a.start)
    f0 = dict(types=list(f.particles.types), typeid=tid.astype(np.uint32), diameter=(2 * r).astype(np.float32),
              charge=q.astype(np.float32), mass=m.astype(np.float32))
    t0 = time.time()
    # pre-relax near-contacts (the brush force diverges as h -> 0)
    import sys as _s; _s.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools"))
    import make_mrj as M
    p, *_ = M.fire(p % L, r + 1.5, L, r.max() + 1.5, maxit=50000)
    p %= L
    if a.equil:
        s = system(p, r, m, q, L, a, "lock", [], [])
        p, L = run(s, p, a.equil, a, "equil", t0)
        write(os.path.join(a.outdir, "wet.gsd"), f0, p, L)
    pr, g = gaps(p, r, L, 2 * r.max() + a.h_lock)
    sel = g < a.h_lock
    bonds, h0 = pr[sel], g[sel]
    nb = np.bincount(bonds.ravel(), minlength=len(p))
    # percolation: largest connected component
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    nc, lab = connected_components(coo_matrix((np.ones(len(bonds)), (bonds[:, 0], bonds[:, 1])), shape=(len(p), len(p))))
    big = np.bincount(lab).max()
    print(f"N {len(p)}; UV lock: {len(bonds)} crosslinked pairs (h < {a.h_lock} nm), {2 * len(bonds) / len(p):.2f} per sphere; "
          f"unbonded spheres {np.mean(nb == 0):.3f}; largest cluster {big / len(p):.3f}", flush=True)
    np.save(os.path.join(a.outdir, "bonds.npy"), np.column_stack([bonds, h0]))
    for stage, n in zip(("lock", "salt", "dry"), a.steps):
        h_use = h0 if stage != "dry" else np.full(len(h0), a.g_dry)
        s = system(p, r, m, q, L, a, stage, bonds, h_use)
        p, L = run(s, p, n, a, stage, t0)
        write(os.path.join(a.outdir, f"{stage}.gsd"), f0, p, L)
        pr2, g2 = gaps(p, r, L, 2 * r.max() + 40)
        phi = (4 / 3 * np.pi * r ** 3).sum() / L.prod()
        print(f"{stage}: box {L.round(1)}, phi {phi:.3f}, contacts gap<{a.g_dry + 2:.0f} nm {2 * (g2 < a.g_dry + 2).sum() / len(p):.2f}, "
              f"median nearest gap {np.median(np.sort(g2)[:len(p)]):.1f} nm", flush=True)


if __name__ == "__main__":
    main()
