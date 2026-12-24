# Volume-fraction scan of the frozen charged liquid (Dec 2026)

Question: is phi = 0.50 a colour optimum? Same interactions at every phi (Yukawa MC, 44 kT contact, Debye 30 nm at
d = 210 nm, tri-modal 195/210/225), one realisation each. Structure rescaled so the S_V peak sits at the same
backscattering wavelength (d 204-212 nm). Optics as Fig. 3: Meep, ~2.92 um film on glass, light from the glass side,
n = 1.59, x/y average, res 40.

| phi | d (nm) | C* | hue | R peak | R 650-750 | S_V peak | S_V(red 700) |
|---|---|---|---|---|---|---|---|
| 0.40 | 204 | 32.1 | 251 | 0.486 @ 463 | 0.088 | 4.27 | 0.064 |
| 0.45 | 205 | 34.4 | 266 | 0.506 @ 452 | 0.085 | 4.24 | 0.052 |
| 0.50 | 210 | 28.7 | 254 | 0.493 @ 469 | 0.098 | 4.33 | 0.044 |
| 0.55 | 211 | 27.3 | 253 | 0.447 @ 466 | 0.115 | 4.37 | 0.045 |
| 0.60 | 212 | 24.0 | 250 | 0.455 @ 477 | 0.120 | 3.77 | 0.045 |

phi 0.50 rerun reproduces the Fig. 3 film (C* 28.7 vs 28.6, |dR| <= 0.005).

Files: prepare.py (S_V, rescale, slabs, meep_cmds.sh), analyse.py (phi_scan.png/pdf, phi_scan.json), summary.json.
Notes: phi 0.60 MC started from an overlap-free FIRE packing (radii x1.005) with --dx 2. Runs at 0.45 and 0.60 used
--tmax 400 (the all-glass normalisation run stalled at a decay ratio ~6e-6, the known DC residue).

## Tidy3D, Fig. 5 set-up (18 Dec 2026, ~4.9 FC)

Same slabs scaled by 0.9246 (d ~ 189-194 nm), dispersive PS, light from air, black backing (n_sub 1.0), 2.70 um,
20 steps/lambda, run-time factor 500, x/y average (`t3d_compare.py` -> t3d_phi_scan.png/json). Outputs in
optics/tidy3d/phiscan<phi>_194air_s20_<pol>*. Final field decay 5-7e-4, as in the Fig. 5 runs.
Drafts for phi 0.55 and 0.60 were uploaded for the estimate but not submitted.

| phi | C* | hue | R peak | red R 650-750: spec / diffuse | Meep C* |
|---|---|---|---|---|---|
| 0.40 | 56.1 | 288 | 0.459 @ 432 | 0.008 / 0.017 | 32.1 |
| 0.45 | 55.7 | 292 | 0.469 @ 426 | 0.011 / 0.015 | 34.4 |
| 0.50 | 50.8 | 288 | 0.444 @ 440 | 0.011 / 0.023 | 28.7 |

Added 18 Dec 2026 (~3.1 FC): phi 0.35 (d 184 nm in the Tidy3D scale) C* 63.5, hue 293, R peak 0.502 @ 430, red spec/diff
0.004/0.016; phi 0.385 (d 187 nm) C* 59.4, hue 291, R peak 0.497 @ 423, red 0.008/0.017. Structure: S_V peak 4.03 / 4.28,
S_V(red) 0.079 / 0.062. C* keeps rising down to phi 0.35: no optimum inside 0.35-0.50.
Added 18 Dec 2026 (~2.8 FC): phi 0.30 (d 178 nm) C* 62.6, hue 292, R peak 0.502, red spec/diff 0.004/0.013;
phi 0.25 (d 174 nm) C* 62.7, hue 293, R peak 0.521, red 0.006/0.011. S_V peak 3.98 / 3.76, S_V(red) 0.108 / 0.184.
Result: C* rises from 50.8 (0.50) to a plateau of 62.6-63.5 for phi 0.25-0.35 (within the +-1.5 realisation spread).
Added 18 Dec 2026 (~2.3 FC; MC box z 3.90 um so the rescaled slab still fills 2.7 um): phi 0.20 (d 165 nm) C* 58.9,
hue 292, R peak 0.491 @ 417; phi 0.15 (d 153 nm) C* 49.4, hue 286, R peak 0.439 @ 415. S_V peak 2.82 / 2.08,
S_V(red) 0.42 / 1.03. Final picture: C* turns over below phi 0.25; plateau ~63 at phi 0.25-0.35; 50.8 at 0.50.
Total Tidy3D spend for the scan ~13 FC.

## phi 0.55 / 0.60 in Tidy3D (~3.4 FC): C* 47.6 / 42.2. Full Tidy3D scan phi 0.15-0.60, ~16.7 FC in total.

## Network metrics against phi (18 Dec 2026)
- metrics_phi.py: Table S3 procedure (4 tomogram-sized blocks, gap < 20 nm solid network, SNOW void network) for all phi,
  plus periodic metrics (network_metrics.py); 0.50 / MRJ / A. graafi taken from network/hemmann_compare.json.
  The gap rule gives Z < 1 below phi 0.45 (charged spheres do not come within 20 nm): periodic runs fail there (logged).
- shell_metrics.py: solid network with bonds = first neighbour shell (r < first minimum of g(r)), blocks + periodic,
  for all phi, MRJ and A. graafi. Shell networks are triangle-rich (ring size 3 throughout).
- figS1_phi.py -> figS1_phi_page1.png/pdf (colour, S_V, both solid networks), figS1_phi_page2.png/pdf (void, periodic).
- cstar_fit.py: parabola for phi 0.15-0.40 -> phi_opt 0.296 +- 0.004, C*max 64.2 +- 0.8 (cstar_fit.png/json)

## Realisations (18 Dec 2026, ~22.3 FC; seeds/ folder, prepare_seeds.py, realisations.py)
Seeds 2-4 at phi 0.25-0.40 (same sphere sizes as seed 1), Tidy3D Fig. 5 set-up. C* mean +- s.d. (n = 4):
0.25 62.2 +- 1.6 | 0.30 63.2 +- 1.5 | 0.35 61.4 +- 1.4 | 0.385 57.8 +- 1.3 | 0.40 56.9 +- 2.2. Single-realisation s.d. 1.6.
Weighted parabola (phi 0.15-0.40, s.e.m. weights): phi_opt 0.294 +- 0.004, C*max 63.4 +- 0.5, chi2 1.4 / 4 dof.
Tidy3D total for the phi study ~39 FC.
