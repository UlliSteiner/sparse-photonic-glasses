# Feasibility tests for a phi ~ 0.30 locked film (18 Dec 2026)

## 1. Crystallisation (crystal.py -> crystal.json)
yk_phi0.30_repel (10k MC sweeps) vs long_phi0.30_repel (100k sweeps, seed 11).
| | crystal-like (ten Wolde, >= 8 bonds, 0.7) | q6bar | q4bar | S_V peak | FWHM |
|---|---|---|---|---|---|
| 10k | 0.16 % | 0.180 | 0.038 | 3.98 | 0.69 |
| 100k | 0.82 % | 0.175 | 0.031 | 4.38 | 0.60 |
No crystallisation; the liquid order sharpens slowly (S_V peak up 10 %).

## 2. Partner lock at phi 0.30 (lock.sh rp per q; lock_analyse.py -> lock_analysis.json)
Recipe = charged_lock/ens/realise.sh: neutral partners, PACSim A 60k, partners charged, B 150k. PS -20 mV.
Bonds: partner-PS surface gap < 20 nm; S_V of PS only.
| partner r (nm) | per PS | q (mV) | PS-PS bridges per PS | Zb < 3 | S_V peak | FWHM | S_V red |
|---|---|---|---|---|---|---|---|
| (unlocked) | | | | | 3.98 | 0.69 | 0.109 |
| 25 | 3 | 80 | 6.0 | 1.6 % | 1.98 | 1.40 | 0.337 |
| 35 | 2 | 80 | 7.5 | 0.2 % | 2.31 | 1.20 | 0.276 |
| 35 | 3 | 80 | 8.0 | 0 | 2.52 | 0.89 | 0.272 |
| 35 | 2 | 40 | 4.1 | 20 % | 3.03 | 0.80 | 0.221 |
| 35 | 3 | 40 | 4.9 | 9 % | 2.93 | 0.99 | 0.223 |
| 45 | 2 | 80 | 9.5 | 0 | 2.99 | 0.80 | 0.234 |
| 45 | 3 | 80 | 9.9 | 0 | 3.07 | 0.80 | 0.223 |
| 45 | 2.45 (insertion limit) | 40 | 6.9 | 1.4 % | 3.52 | 0.80 | 0.172 |
All networks percolate (largest cluster 98-100 %), direct PS-PS contacts <= 0.16 per sphere.
The S_V damage happens in the first 300 ps after charging (pulling spheres together): median nearest PS surface gap
48 nm at phi 0.30 (12 nm at phi 0.50), 39 nm after the best lock. Rule: partner diameter ~ the typical gap, weak charge.

## 3. Drying shrinkage (compress.py, shrink.py -> shrink.json; Tidy3D Fig. 5 set-up, seed-1 slab, sphere sizes kept)
| | film phi | lam_peak | R_peak | C* |
|---|---|---|---|---|
| ref | 0.28 | 428 | 0.50 | 62.6 |
| z 5 % | 0.29 | 415 | 0.49 | 61.3 |
| z 10 % | 0.31 | 404 | 0.47 | 51.6 |
| z 15 % | 0.33 | 402* | 0.41 | 39.7 |
| iso 5 % | 0.33 | 417 | 0.49 | 60.2 |
| iso 10 % | 0.38 | 402* | 0.46 | 53.7 |
| iso 15 % | 0.45 | 402* | 0.42 | 45.6 |
*peak at the 400 nm band edge. Most of the C* loss is the blue shift into the violet (sizes not compensated);
the hue-matched phi scan gives 57.8 at 0.385 and 55.7 at 0.45 for comparison.

## 4. Near field at phi 0.30 (nearfield.py -> nearfield.json, nearfield_maps/stats.png)
NOTE (21 Dec 2026): the |E0|^2 normalisation below (<|E|^2> below the film = T|E0|^2) overestimates |E0|^2 where the
transmission is diffuse (x1.7 at 428 nm). Superseded by phi045/nearfield/nearfield_compare.py (zero-order normalisation).
Tidy3D field monitor (tidy3d_film_RT.py --field-wl), x pol, 428 (peak) / 470 / 650 nm; |E|^2 normalised to the
incident |E0|^2 via the transmitted side (air backing: <|E|^2> = T |E0|^2).
| | 428 | 470 | 650 |
|---|---|---|---|
| film mean | 1.15 | 1.21 | 1.01 |
| I_PS / I_air | 0.66 | 0.66 | 0.55 (quasi-static 9/(eps+2)^2 = 0.56) |
| share of |E|^2 in PS (vol 28 %) | 21 % | 21 % | 18 % |
| top 1 % voxels in air | 98 % | 99 % | 99.6 % |
| hot spots: mean abs cos to E (random 0.5) | 0.74 | 0.82 | 0.87 |
| air shell (< 30 nm): pole/equator | 1.6 | 2.1 | 2.4 |
| depth profile (top -> bottom) | 1.6 -> 0.45 | ~1.4 max at 1 um -> 0.7 | flat 1.0, period 270 nm standing wave |

## 5. Follow-up Tidy3D (followup_slabs.py, followup.json; 4.1 FC)
| film | C* | hue | peak (nm) | R_peak | R_red (diffuse) |
|---|---|---|---|---|---|
| phi 0.30 reference | 62.6 | 292 | 428 | 0.50 | 0.017 (0.013) |
| best lock (rp 45, +40 mV), partners kept as PS | 44.7 | 283 | 440 | 0.46 | 0.044 (0.037) |
| same lock, partners removed | 54.4 | 291 | 419 | 0.52 | 0.030 (0.027) |
| iso 10 % shrink, uncorrected | 53.7 | 294 | 402 | 0.46 | 0.028 |
| iso 10 % shrink, sizes x1.045 (hue-corrected) | 53.7 | 289 | 426 | 0.46 | 0.025 |
| liquid phi 0.385 (seed 1; mean of 4 = 57.8) | 59.4 | 291 | 423 | 0.50 | 0.025 |
Correction to section 3: the shrinkage loss is NOT mainly hue; hue-corrected iso 10 % keeps C* 53.7.
Lock: ~8 C* from the PS rearrangement, ~10 more from the partners' own (red, diffuse) scattering.

## 6. Lock vs phi (lock.sh with PHI=; lock_slab.py; Tidy3D Fig. 5 set-up, partners as PS; lock_phi_C.json)
| phi | liquid C* (seed 1; 4-seed mean) | lock +40 mV | lock +80 mV |
|---|---|---|---|
| 0.30 | 62.6; 63.2 | 44.7 (45 nm) | - |
| 0.40 | 56.1; 56.9 | 48.7 (35 nm; 7 % of PS < 3 bridges) | 42.6 (35 nm) |
| 0.45 | 55.7 | **52.5** (30 nm; 10 % < 3 bridges) | 48.6 (30 nm) |
| 0.50 | 50.8 | no percolation | 45.7 +- 1.5 (Fig. 5, 25 nm, 4 realisations) |

## 7. Stealthy from seed 4 (make_stealthy.py --start, chi 0.40, K d 4.33; stealthy_s4_plot.py)
Tidy3D: C* 47.8 (hue 274) vs 65.5 for the seed-4 liquid. Red (600-750 nm) R drops 0.022 -> 0.017, but the
suppressed weight reappears just above K (k d 4.3-5.2 = 500-600 nm in this film): R 500-550 nm 0.10 -> 0.18.
