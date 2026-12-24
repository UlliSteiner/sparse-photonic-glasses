# Dense amorphous PS network with no large pores: experimental recipe

Translated from the PACSim simulations in `work/amorphous/` (route 1 + feeding:
`route1_stage1_lam6.5` → `feed1_lam6.0` → `feed1_lam6.0_dep`).
Target: an amorphous PS sphere network (PS spheres in direct contact, ~2.3 PS–PS contacts per
sphere, PS volume fraction ≈ 0.24–0.27) with **no pore larger than about one PS sphere**, obtained by
dissolving the PMMA spheres out of a dense binary PS/PMMA glass.

> **Status.** The interaction parameters below are the ones simulated. The step from model to
> experiment is approximate (effective surface potentials, brush model, ideal-polymer depletion).
> Calibrate the salt and depletant windows in a scan; every critical number lists its own window.
> Steps marked **[to validate]** are my proposals and were not simulated.

---

## 1. Ingredients

| # | Material | Specification | Role |
|---|---|---|---|
| 1 | **PS particles, cross-linked** | diameter **210 nm** (radius 105 nm), CV ≈ 5–8 % (some polydispersity helps keep the structure amorphous, §4B); ~1–2 wt % divinylbenzene (DVB) cross-linker; **negative, weakly charged**: target surface (ζ) potential **−20 mV** in 2.5 mM NaCl | large spheres, the final network |
| 2 | **PMMA particles, linear (not cross-linked)** | diameter **170 nm** (radius 85 nm), CV ≈ 5–8 %; **positive, strongly charged** (amidine end groups): target ζ **+80 mV** in 2.5 mM NaCl | small spheres: glue, later dissolved |
| 3 | Pluronic **F108** (PEO₁₃₂–PPO₅₀–PEO₁₃₂) | — | steric brush, ~10 nm (model: L = 10 nm, σ = 0.09 nm⁻²) |
| 4 | NaCl | analytical grade | sets the Debye length |
| 5 | **PEO**, M_w ≈ **50 kg/mol** (R_g ≈ 12 nm in water) | narrow dispersity if possible; PEO 35k (R_g 9.6 nm) and 100k (17.7 nm) bracket it | depletant |
| 6 | Water | Milli-Q, 18.2 MΩ cm, degassed | solvent |
| 7 | Glacial acetic acid | ≥ 99.7 % | dissolves PMMA, not PS |
| 8 | Isopropanol (IPA), ethanol | anhydrous | rinsing, solvent exchange |
| 9 | Liquid CO₂ | for critical-point drying (CPD) | drying without capillary collapse |
| 10 | Dialysis tubing / cassettes | regenerated cellulose, MWCO ≥ 100 kDa (lets free F108 and PEO pass, keeps particles) | buffer exchange |
| 11 | Glass coverslips / Si wafers | — | substrate for the planar face (see §6) |

**Particle synthesis**, if not bought:
- **PS (cross-linked, negative, weakly charged):** surfactant-free emulsion polymerisation (SFEP) of styrene (inhibitor removed) with 1–2 wt % DVB, initiated by potassium persulfate (KPS), 70 °C, N₂, about 24 h. Keep the charge low with a low KPS amount. Alternatively, copolymerise ~1 wt % acrylic acid and set the charge through pH (carboxyl groups are partly protonated at pH ≈ 4–5). Tune the size to 210 nm with monomer content and ionic strength.
- **PMMA (linear, positive):** SFEP of MMA initiated by the cationic initiator **V-50** (2,2′-azobis(2-methylpropionamidine) dihydrochloride), 70 °C, N₂. This gives amidine-terminated, positively charged particles. **No cross-linker**, so that the PMMA dissolves later.
- Clean both by repeated centrifugation and redispersion, or by dialysis against Milli-Q water, until the conductivity is < 5 µS/cm.

**Why these choices.** The simulations show that like-charged large spheres never touch under brush + electrostatics alone. Two things are needed:
1. weakly charged PS (−20 mV), so that PS–PS repulsion is only about 3.6 kT at brush contact;
2. a depletant that pulls PS spheres together. Depletion grows with particle size, so it acts most strongly between PS spheres.

The strongly charged PMMA (+80 mV) binds to PS (glue) but repels other PMMA.

---

## 2. Characterise before assembly

| Quantity | Method | Target |
|---|---|---|
| Size and dispersity | DLS + SEM | 210 / 170 nm, CV ≈ 5–8 % |
| Brush thickness | DLS before and after F108 | hydrodynamic radius +8 to 12 nm |
| Surface potentials | ζ-potential in 2.5 mM NaCl, bare particles | PS −15 to −25 mV, PMMA +70 to +90 mV |
| Number concentrations | dry mass + density (PS 1.05, PMMA 1.18 g/cm³) | — |

For 1:1 number ratio the mass ratio is **PS : PMMA = 1.68 : 1**.

---

## 3. Brush coating

1. Add F108 to each stock separately to **1 wt %**. Particles ~2–5 wt %.
2. Rotate gently overnight at room temperature. The PPO block adsorbs on PS and PMMA, and the PEO blocks form the brush.
3. Dialyse (MWCO ≥ 100 kDa) against **0.1 wt % F108** in Milli-Q water to remove excess polymer. **Keep 0.1 wt % free F108 in every medium from now on**, so the brush stays saturated.

---

## 4. Assembly protocol

Debye length ↔ NaCl concentration (25 °C, 1:1 salt): λ_D [nm] = 0.304 / √(c [M]).

| Stage | Model condition | Experimental condition | Simulated outcome |
|---|---|---|---|
| A. Blob formation | λ = 6.5 nm, PS–PMMA well −8.5 kT | **2.2 mM NaCl**, 0.1 wt % F108 | dense amorphous binary blobs |
| B. Feeding (growth) | λ = 6.0 nm, well −6.6 kT | **2.6 mM NaCl** | blobs grow one particle at a time; denser, fewer pores |
| C. Depletion lock | λ = 5.0 nm + depletant 12 nm at φ = 0.5 | **3.7 mM NaCl + PEO 50k, ≈ 6 g/L (0.6 wt %)** | 95 % of PS spheres in direct contact; no pore > 1.4 r_PS |

In this brush-limited model, **more salt means weaker attraction**: the attractive tail is screened before it reaches past the brushes. The well depth changes by about 1 kT for every 0.1 nm of Debye length, i.e. a few tenths of a mM. **Calibrate stage A** with a scan of 1.9–2.6 mM in 0.1 mM steps. Choose the highest salt that still forms compact blobs within a few hours, then set stage B 0.3–0.4 mM above it.

### Stage A: blob formation (direct quench)
1. Bring the PS and PMMA stocks **separately** to 2.2 mM NaCl, 0.1 wt % F108. Each is stable alone, because like charges repel.
2. Total colloid volume fraction **1–2 vol %**. Per mL at 1 vol %: 6.9 mg PS + 4.3 mg PMMA (1.35 × 10¹² particles of each kind, with 5 % excess PMMA).
3. Mix quickly (inject one stock into the other while vortexing gently, then roll). This is the equivalent of the simulated quench.
4. Let blobs form at 25 °C without agitation. Monitor by optical microscopy (blobs > 1 µm become visible) and DLS. Stop when the blobs are compact (rounded) and few free particles remain: typically hours.
   - Too slow / no blobs → lower the salt by 0.1 mM.
   - Branched, open flocs → raise the salt by 0.1 mM. The attraction is too strong (gel regime: −15 kT and deeper made open gels in the simulations).

### Stage B: feeding (repeat to grow)
1. Raise NaCl to **2.6 mM** by adding a concentrated NaCl / 0.1 wt % F108 solution dropwise while stirring gently.
2. Feed fresh particles **as two separate streams** (syringe pumps), each stock at 2.6 mM NaCl, 0.1 wt % F108:
   - PS and PMMA at 1:1 number ratio, with **5 % excess PMMA**. In the simulation the leftover free particles were mostly the large spheres.
   - Total feed per cycle ≈ 3× the particle number already in the blobs; the simulated cycle grew 1 k → 4 k particles.
   - Feed **slowly** over several hours, so that the free-particle concentration stays low. New particles then attach to existing blobs rather than nucleate new ones, as seen at −6.6 kT. Feeding too fast or at lower salt (stronger attraction) lets small clusters stick on, and that trapped voids up to 2.5 r_PS in the simulation.
3. Repeat cycles to grow the blobs. Check density and pores on samples (§7).
4. **Crystallisation risk.** The dense amorphous blob is only **metastable** at the feeding salt. In a long feeding run (8 M simulation steps in total), CsCl-like crystallites grew in the slowest-growing part of the blob, reaching 40–65 % crystal-like particles there. Keep feeding cycles short and move on to stage C promptly. Do **not** use extremely monodisperse particles: a size spread of **CV ≈ 5–8 %** suppresses crystallisation (the simulations used perfectly monodisperse spheres, the worst case).

### Stage C: depletion lock
1. Add **PEO 50k** first, at the feeding salt (2.6 mM), from a 5 wt % stock, slowly, to **≈ 0.6 wt % (6 g/L)**. Start the scan at 0.3–1.0 wt %. The model treats PEO as an ideal polymer and so overestimates depletion at c/c* ≈ 0.5, so the real optimum is likely higher.
2. **Then** raise NaCl to **3.7 mM**. **Do not raise the salt before adding PEO:** at 3.7 mM without depletant the PS–PMMA attraction is only a few kT and the blobs could dissolve.
3. Wait (simulation: locked within the first quarter of the run, then unchanged). PS spheres now touch directly, held by the depletion attraction.

---

## 5. From composite to PS network [to validate]

The PS network is held only by **~2.3 PS–PS contacts per sphere**, far below mechanical rigidity for unbonded contacts. **Bond the PS contacts before removing the PMMA**, and avoid capillary forces.

**Option 1: thin samples (≤ ~1–2 µm), DUV route, as in PS-b-PMMA lithography**
1. Deposit or sediment the locked composite onto the substrate (§6). Exchange the medium for water by dialysis, then dry slowly, or freeze-dry.
2. Expose to **deep UV (254 nm)**. This cross-links PS and causes chain scission in PMMA. Doses of a few J/cm² are standard for PS-b-PMMA films. Penetration is limited by PS absorption at 254 nm, so this suits only thin layers.
3. Develop in **glacial acetic acid** (a few minutes), rinse in water or IPA, and dry by **critical-point drying**.

**Option 2: thick samples (5–20 µm), cross-linked-PS route**
1. Dry the composite slowly, or exchange water → ethanol → CO₂ and use CPD. The PMMA keeps the structure supporting itself while it dries.
2. Optional gentle **neck-sintering at 95–105 °C** for 5–30 min, to bond the PS–PS contacts. Cross-linked PS softens but does not flow. Check by SEM that the PMMA does not deform; linear high-M_w PMMA has T_g ≈ 105–120 °C.
3. Dissolve the PMMA in **glacial acetic acid** (PS is a non-solvent; cross-linked PS barely swells): 2 × 30 min, then fresh acid overnight. Acetone also dissolves PMMA, but it swells PS more.
4. Exchange acid → IPA → liquid CO₂ and **critical-point dry**.

Result: a PS sphere network at PS volume fraction ≈ 0.24–0.27 (core volume, measured inside the structures: dense blob 0.27, best film 0.24), with air in the volume the PMMA occupied (~15 %; total solids before removal ≈ 0.39–0.42) plus the interstitial space, i.e. ~75 % void.

---

## 6. Planar face (substrate) [to validate]

For one optically flat surface, grow the blob/film on a flat substrate that **attracts PS and repels PMMA**: a **positively charged** surface, e.g. glass silanised with APTES, or coated with a thin polycation layer and then F108.

**Simulation results so far:**
- `sub1_*`, **+30 mV**: too weak. A pre-formed blob touched the substrate only at one point.
- `sub2/`, **+55 mV, film grown from the substrate**: the substrate **templates CsCl crystal islands**. A pure-PS first layer with PMMA on top is a CsCl (100) plane, so the bottom ~1 µm was ~50 % crystal-like (square-lattice patches 1–1.5 µm wide), even with a 5 % size spread. The islands did not merge into a film. After the depletion step most PS left the substrate (no wall depletion in the model).
- **Consequence:** a uniform PS-attracting, PMMA-repelling substrate is **not** suitable for an amorphous film.

**Proposed instead [to validate]: a random PS template.**
1. Adsorb a **random sub-monolayer of PS spheres** (same 210 nm PS) irreversibly onto a positively charged substrate. Glass coated with PEI or APTES works; use low salt so adsorption is fast and random (RSA-like), reaching ~40–50 % coverage. Then fix the layer, e.g. by brief annealing, or simply rely on the irreversible electrostatic adsorption.
2. Coat with F108 as in §3.
3. Grow the film on this template under the stage-B conditions. A random template offers no lattice to copy, and its sphere centres define the optical interface plane.
4. Feed gradually (low free-particle concentration), so that particles attach to the film rather than nucleate blobs in the bulk.
Simulated in `sub3/` and `sub4/` (fixed random PS template, 40 % coverage):
- **Interface: works.** A dense, amorphous bottom layer forms on the template (3–6 % crystal-like, against ~50 % on the uniform substrate), and 98 % of template spheres are bonded to the film.
- **Bulk: amorphous** (2–5 % crystal-like) with a percolating PS network (97 % of PS bonded to PS, ~2.4 bonds per sphere).
- **Open problem: rough top and voids.** Sticky, nearly irreversible attachment at 2.6 mM gives rough, mushroom-like growth: top roughness 0.8–1.1 µm rms, voids up to 0.4–0.6 µm. For optics this matters less if only the bottom face must be planar (the top can be planarised, e.g. by overcoating), but the voids are a problem. **Annealing step** (`sub4/anneal`): hold for a while at slightly higher salt (λ = 5.7 nm ≈ 2.85 mM NaCl; 3 M steps) before the PEO lock.
  - Removes the overhangs: top roughness 0.79 → 0.58 µm rms, largest void 0.56 → 0.35 µm. The film stays amorphous (5–7 % crystal-like).
  - PS network improves: 99 % of PS bonded to PS, 2.9 bonds per sphere.
  - Costs: ~10 % of particles detach, and the packing loosens slightly. The volume fraction in pores larger than one PS radius rises from 2.4 % to 5 %.
  - Recommended: an annealing step of ~1/3 of the feeding time at +0.2–0.3 mM NaCl, then PEO, then raise salt.
- **Layer-wise feed and anneal** (`sub5/`): the best film so far.
  - 12 cycles, each a dilute feed (free particles only within ~1 µm of the film) at 2.6 mM, then a short anneal at ~2.85 mM (half the feed time).
  - Dense, compact film: largest void only 174 nm (1.7 PS radii); 0.9 % of the volume in voids wider than one PS radius; 4–5 % crystal-like.
  - 96 % of PS bonded to another PS, 2.4 bonds per sphere.
  - Growth is slow, ~60 nm per cycle, and still patchy: 0.8 µm mean thickness, 0.24 µm rms, thinnest area 0.31 µm.
  - Experimental equivalent: continuous slow co-feed of both species at low concentration, interleaved with brief salt up-steps (or simply a constant salt slightly above the feeding value), for many hours.
  - **Continued to 3 µm** (45 cycles in total, `sub5/dep2`): a continuous, amorphous film on a flat face.
    - 19,000 particles; 3.0 µm mean thickness, 0.56 µm top roughness (rms), thinnest area 1.9 µm.
    - Largest void 221 nm; 1.1 % of the volume in voids wider than one PS radius.
    - 2–8 % crystal-like at every height.
    - 97 % of PS bonded to another PS, 2.3 bonds per sphere.
    - Interior PS 0.23, PMMA 0.155.
    - Growth rate stayed constant at ~65 nm per cycle.
- **Anchoring after PMMA removal** (analysis of `sub5/dep2`):
  - A PS (negative) template binds the film mainly through PMMA: 3,451 PMMA–template contacts against 254 PS–template contacts (3.4 per µm²).
  - 90 % of the PS stays connected to the template once the PMMA is removed. The interface is the weakest plane: 3.5 PS contacts per µm², against ~6 per µm² inside the film.
- **Positive template recommended** (`sub6/`):
  - Template of 200–210 nm spheres at about +80 mV that do **not** dissolve in acetic acid, e.g. cross-linked amidine-PS or aminated silica, adsorbed at random (~40 % coverage) on glass.
  - At the same growth stage it binds PS directly: 28 PS contacts per µm² (×5.7), 98 % of template spheres holding PS, only 95 PMMA–template contacts.
  - The first layer is 87 % PS, and the film stays amorphous near the template (3 % crystal-like).
  - The weakest plane moves up, to just above the first PS layer (~4.3 PS contacts per µm² at 400 nm, in a 1 µm film).
  - PS–PS contacts must still be bonded before the PMMA is dissolved. The template must also be fixed to the glass, by annealing (PS) or covalent linking (silica).
  - **Grown to 3 µm on the positive template** (`sub7/`; first 3 cycles fed with a PS excess, PMMA:PS ≈ 0.6:1):
    - The template interface stays strong: 29 PS contacts per µm², 99 % of template spheres holding PS.
    - The film is amorphous (3 % crystal-like) and compact (largest void 212 nm). Top roughness is 0.41 µm rms.
    - **The second layer is PMMA-rich (36 % PS)** and is now the weakest plane, at 3.6 PS contacts per µm² against ~5 inside the film. This matches the PS-template film's weakest plane (3.5 per µm², at its interface).
    - The PS excess in the first cycles barely changes this: 4.3 → 5.2 per µm² at 1 µm thickness, and back to 3.6 at 3 µm.
    - 85 % of the PS stays connected to the substrate (90 % on the PS template). The film as a whole is PMMA-rich (43 % PS), so feed PS:PMMA ≈ 1:1 without extra PMMA.
    - Conclusion: the positive template moves the PS–PMMA layering up by one layer instead of removing it. Some bonding step that welds PS–PS contacts (§5) is required in every variant.
- **Mixed template** (`sub8/`, 1 µm film): a random 50:50 mix of permanent positive (+80 mV) and negative (−20 mV, cross-linked PS) spheres.
  - **Removes the layering:** the PS share is 40 / 46 / 45 / 44 % from the bottom up, against 96 / 41 % on the positive template and 4 / 52 % on the PS template.
  - Anchors PS directly at 15 contacts per µm², half the positive template's and four times the PS template's; 72 % of template spheres hold PS.
  - Weakest plane in the bottom 0.5 µm: 4.9 PS contacts per µm², against 4.3 (positive template) and 4.0 (PS template), a modest gain.
  - 95 % of the PS stays connected to the substrate; amorphous (2–5 % crystal-like); largest void 204 nm.
  - Lowering a *uniform* template potential does not help: a positive surface binds only PS at any potential, and a negative one only PMMA.
  - Preparation [to validate]: adsorb the positive spheres on negatively charged glass first (partial coverage, ~20 %), then the cross-linked PS spheres from low-salt solution onto the remaining glass and next to the positive spheres. Then fix both to the glass (anneal or covalent link).
  - **Grown to 3 µm** (`sub8/dep2`, 1:1 feed after cycle 12): the best-anchored film.
    - Weakest plane 4.6 PS contacts per µm² (at ~350 nm), against 3.0 on the PS template and 3.6 on the positive template; ~85 % of the film interior's ~5.5.
    - 14.5 PS–template contacts per µm²; 88 % of the PS stays connected to the substrate.
    - Amorphous (1 % crystal-like in the bottom 0.6 µm, 4 % overall); largest void 254 nm; top roughness 0.35 µm rms.
    - Optics on glass are the same as on the PS template: R 0.43 / 0.36 / 0.21 / 0.12 / 0.07 in 100 nm bands from 400 nm, almost all diffuse. **The template choice can be made on mechanical grounds alone.**


---

## 7. Quality control

| Check | Method | Simulated reference |
|---|---|---|
| Blobs compact, not branched | optical microscopy, SEM of dried aliquots | compact, aspect ratio ≤ 1.5 |
| No crystallinity | SEM / FFT of cross-sections, SAXS | ⟨q6⟩ ≈ 0.24, < 6 % crystal-like particles |
| PS–PS contacts | SEM after PMMA removal | 2.3 contacts per PS sphere |
| No large pores | FIB-SEM tomography → largest empty sphere | ≤ 150 nm radius (1.4 r_PS); < 0.3 % of interior volume can hold a sphere of radius 105 nm |
| PMMA fully removed | FTIR (C=O band at 1730 cm⁻¹ disappears), mass loss | — |

---

## 8. Parameter summary (model ↔ experiment)

| Parameter | Model | Experiment |
|---|---|---|
| Large spheres | r = 105 nm, ψ = −20 mV, mass ∝ r³ | PS-DVB 210 nm, ζ ≈ −20 mV |
| Small spheres | r = 85 nm, ψ = +80 mV | PMMA 170 nm (V-50), ζ ≈ +80 mV |
| Brush | L = 10 nm, σ = 0.09 nm⁻² | F108, 0.1 wt % free |
| Stage A | λ_D = 6.5 nm, 4 M steps | 2.2 mM NaCl, hours |
| Stage B | λ_D = 6.0 nm, 1:1 gas, ~3× particles per cycle | 2.6 mM NaCl, slow dual feed, 5 % excess PMMA |
| Stage C | λ_D = 5.0 nm, AO depletant R = 12 nm, φ = 0.5 | PEO 50k ≈ 0.6 wt % (scan 0.3–1.0), then 3.7 mM NaCl |
| Number ratio | 1:1 | 1:1 + 5 % PMMA |
| Colloid volume fraction | 5 % (to speed up the simulation) | 1–2 vol % |
| Temperature | 298 K | 25 °C |

---

## 9. Kinetics caveat and centrifugal deposition (PACS-MC, 2026-12-13)

- PACSim's default friction (γ = 0.0016 ps⁻¹) makes particles move almost ballistically.
  - With water-like, diffusive dynamics (PACSim at γ = 1 ps⁻¹, and the calibrated MC code `work/mc`),
    the feed protocol above gives open, branched films: φ ≈ 0.1, 15% of PS anchored.
  - Neither weaker bonds (λ 5.3–5.7 nm) nor alternating single-species feeds fix this.
- **A downward body force during deposition does:** Péclet number Pe = F r/kT ≈ 3 on the PS spheres,
  i.e. centrifugation at ~50,000 g for 210 nm PS (Δρ 0.05 g/cm³); PMMA feels ~1.9× more.
  - With a PS-rich feed (20% of PS without a PMMA partner) and a long depletion lock, a 10 × 10 µm, 3 µm film
    (`work/mc/runs/film10_T3`) gives:
    - φ 0.45, PS–PS 3.0 contacts per PS, 0.4% of volume in pores > 105 nm;
    - amorphous;
    - 97% of PS anchored.
  - Lower force (Pe 2) should bring φ to ≤ 0.42 [to test].
- Experimental options:
  - ultracentrifugation of the substrate during the slow co-feed;
  - or filtration / flow towards a porous substrate (Pe 1 ≈ 20 µm/s flow velocity for 105 nm spheres).
- Optics of the centrifugal film (Meep, 4 × 4 µm block, PS n = 1.59 on glass, light from the glass, polarisation-averaged;
  `amorphous/optics/glass_T3_PS_*`, figure `glass_T3_vs_MD_RT.png`):
  - R (specular) in 100 nm bands from 400 nm: 0.49 (0.05) / 0.37 / 0.22 / 0.13 / 0.08 / 0.05; total R is the same as
    sub8/sub5 within ±0.06.
  - Specular transmission is much higher: 0.17 / 0.41 / 0.66 / 0.80 / 0.89 / 0.92 against 0.12 / 0.29 / 0.51 / 0.66 / 0.77 / 0.83
    for sub8, i.e. diffuse transmission at 600–700 nm about halves (0.12 vs 0.28). Likely causes: the smoother top
    (166 vs 352 nm rms) and fewer large pores.
  - R + T error ≤ 1.1%; polarisation difference ≤ 0.05.
- Reference: a maximally random jammed (MRJ) packing of the same PS spheres (φ 0.633, 6.4 contacts, 0.3% crystal-like;
  `work/mrj`, made by `tools/make_mrj.py`), 2.9 µm slab on glass, periodic 3.97 µm cell
  (`optics/glass_MRJ_PS_*`, figure `glass_MRJ_T3_sub8_RT.png`):
  - R (specular) 0.41 (0.05) / 0.30 (0.08) / 0.18 (0.07) / 0.12 (0.06) / 0.10 (0.06) / 0.10 (0.07);
  - T specular 0.34 / 0.60 / 0.78 / 0.86 / 0.89 / 0.89.
  - The dense MRJ scatters less than the porous networks: blue R 0.41 vs 0.49 for T3, specular T at 500 nm 0.60 vs 0.41.
  - It behaves partly as an effective-medium layer, with thin-film fringes in R and R_spec (n_eff ≈ 1.37).
  - The open PS networks (φ_PS 0.25–0.30, after PMMA removal) are the stronger white scatterers at 400–600 nm.
- Structural colour (`tools/film_colour.py`; CIE colour of the polarisation-averaged total R, daylight; figure
  `optics/colour_swatches.png`). All candidates are pale greyish-blue; none is strongly coloured.
  - Chroma C*: MRJ 2.9 µm 20.7 (peak 458 nm); T3 17.7; sub8 15.2.
  - 1 µm thickness: MRJ 9.0, T3 17.7 (darker).
  - Absorber k = 0.02 in the PS: MRJ 10.7, T3 13.1. Absorption is ~0.4–0.55 at 500 nm, which removes the blue peak as well.
  - In this geometry, transmitted light already leaves the sample (black-backing case), so thinner films and absorbers
    do not help. The limit is the weak structure-factor peak against strong form-factor (Mie) scattering of
    PS (1.59) in air.
  - Options with real leverage: lower index contrast (infiltration), inverse (air-sphere) structures, a much weaker
    absorber, or core–shell particles.
- Disordered diamond-like network (beetle model of Djeghdi et al., Soft Matter 2024; `tools/make_tetra_network.py`):
  - Built from Kern–Frenkel 4-patch spheres, slowly cooled to eps 10 kT. Result: volume fraction 0.45, 3.6 bonds per sphere,
    3.85 contacts per sphere (gap < 15 nm), mean tetrahedral order 0.53 (MRJ 0.36, T3 0.42).
    Files: `mrj/tetra_4x4x3.gsd`, slab `mrj/tetra_slab.gsd`.
  - Optics, PS in air, 2.9 µm: reflectance in 100 nm bands from 400 nm is 0.45/0.41/0.23/0.16/0.11/0.09.
    Colour: C* 15.6, hue 211°, peak 502 nm. This is brighter and greener than MRJ but less saturated (MRJ C* 20.7).
  - Tetrahedral local order alone does not give better colour for PS in air. The beetle's colour additionally relies on
    melanin absorption below ~550 nm, and its tetrahedral order is probably higher than this model's.
- Hyperuniformity (`tools/hyperuniformity.py`). Measure: volume-fraction spectral density chi_V(k)/(rho<v^2>),
  which equals S(k) for monodisperse spheres; in-plane k for the films. Values at k < 0.004 /nm, about 0.1 k_peak:
  - MRJ 0.004, still falling with decreasing k: nearly hyperuniform.
  - Tetrahedral network 0.04 and T3 film 0.02 (T3 PS only 0.085): flat, liquid-like.
  - sub8 MD film and film10_3um: S rises at low k, so large-scale heterogeneity.
  - None of the structures is stealthy.
- Stealthy hyperuniform packings (`tools/make_stealthy.py`; collective-coordinate optimisation of the volume-weighted
  density, so chi_V = 0 for k < K, with hard-sphere constraint):
  - Built at phi 0.50 with the same PS spheres: chi 0.40 (K = 0.74 k_peak; 26 min) and chi 0.30 (3 min).
    chi 0.45 is infeasible at phi 0.50. Files: `mrj/stealthy_chi0.{40,30}.gsd` and `_slab.gsd`.
  - Optics, 2.9 µm on glass. Reflectance in 100 nm bands from 400 nm:
    chi 0.40: 0.43/0.34/0.14/0.08/0.07/0.05, C* 22.8, hue 222°, peak 476 nm;
    chi 0.30: 0.43/0.36/0.19/0.09/0.07/0.05, C* 18.1.
  - chi 0.40 is the most saturated structure so far (MRJ 20.7). The gain comes from suppressing the red and NIR
    background (R 600–900 nm 0.05–0.08 vs MRJ 0.10–0.12). The improvement is modest because the short-wavelength
    (Mie, multiple-scattering) background is unchanged.
- Levers on the stealthy chi 0.40 film (2.9 µm). `meep_film_RT.py --n-fill` fills the film layer with a medium; with
  sphere index 1.0 it gives an inverse structure. C* values:
  - In air: 22.8.
  - Infiltrated, n 1.33: 12.3. Infiltrated, n 1.45: 5.8. Weak scattering and no structural peak: the backscattering
    wavevector at the S(k) peak lies near the form-factor minimum of touching spheres (cf. Magkiriadou et al.,
    PRE 2014). Infiltration should be avoided.
  - Inverse (air spheres in n 1.5): **30.0**, the best so far. R 0.55 at 400–500 nm, 0.11 at 600–700 nm.
    Peak ≤ 410 nm, i.e. too far into the blue; larger voids (~240–260 nm) should move it to 450–480 nm.
  - Weak absorber, k 0.003: 20.7. It absorbs 17% at 450 nm and lowers the background and the peak alike, so no gain.
- Charged-liquid route (`tools/make_yukawa.py`). PS at phi 0.50 with Yukawa repulsion (psi 20 mV, 44 kT at contact),
  equilibrated by MC, then "locked" (repulsion off, 10 kT sticky well with 10 nm range, N sweeps). Structure
  (chi_V/(rho<v^2>), mean over k = 0.016–0.0244 /nm) and S(k) peak height:
  - Debye 30 nm, repelled: 0.008, peak 3.9 (amorphous; 0.5% crystal-like by ten Wolde). Locked: 50 sweeps 0.022,
    200 sweeps 0.034, 2000 sweeps 0.056.
  - Debye 100 nm, repelled: 0.013, peak 3.1. Locked 50 sweeps 0.022.
  - References: MRJ 0.013 (peak 3.1); stealthy 0 (peak 2.1).
  - Optics, 2.9 µm. Reflectance in 100 nm bands from 400 nm and colour:
    - Debye 30, ideal lock (repelled positions frozen): 0.40/0.24/0.11/0.09/0.07/0.05, C* **28.3**, hue 255°, peak 466 nm.
    - Debye 30, sticky lock 50 sweeps: 0.43/0.29/0.15/0.12/0.08/0.06, C* 23.6.
  - Conclusion: the height and narrowness of the S(k) peak (quasi-crystalline short-range order) matters more for
    saturation than exact low-k stealthiness. The repelled liquid beats stealthy chi 0.40 (22.8) because its
    green reflectance is much lower (0.24 vs 0.34 at 500–600 nm).
  - Experimental requirements: arrest with essentially no motion (gelation or bonding at first touch); any rearrangement
    into contact degrades it. S peak 3.9 is above the Hansen–Verlet freezing criterion, so the liquid is metastable
    and could crystallise in experiment.
- Dedicated PACSim MD of the partner-triggered lock (`work/charged_lock/`; build.py, A/, B/, salt_*, analyse.py):
  - Setup: lambda 30 nm, cutoff_factor 6, PBC, gamma 1. 5303 PS at -20 mV and phi 0.50 (from yukawa_d30_repel, gaps
    pre-relaxed to >= 3 nm, otherwise the brush force gives NaN), plus 5303 partners (r 25 nm, mass for Stokes
    diffusion) inserted in the interstices. Partners neutral in stage A (60k steps), switched to +80 mV in stage B (150k).
    Runs at ~1400 steps/s on OpenCL.
  - Stage A, PACSim repelled PS: low-k 0.004, near-cutoff 0.013, S peak 3.2–3.5, surface gap 18 nm (brush-limited).
    MC with the PACSim potential agrees.
  - Stage B: 90% of partners bridge >= 2 PS (2.6 mean) at a 15–20 nm gap, ~-30 kT each. PS structure preserved
    (near-cutoff 0.014, peak 3.1).
  - Salt (lambda 10 / 6 nm) after the lock: near-cutoff 0.014 / 0.015. The structure holds; PS are kept apart by
    the brushes (brush-jammed).
  - Optics of the locked PS + partner positions in air (no drying collapse): R 0.40/0.25/0.12/0.10/0.07/0.05,
    C* **26.3**, hue 253°, peak 464 nm. Second only to the ideal Yukawa liquid (28.3); above sticky lock (23.6),
    stealthy (22.8) and MRJ (20.7).
  - Not modelled: drying (brush collapse, capillary forces), which closes the 18 nm gaps. Needs freeze-drying or
    critical-point drying.
  - Bug fixed: `hyperuniformity.py` now wraps periodic coordinates, because PACSim output is unwrapped. Earlier
    MC-based results are unaffected.
- UV-crosslinkable brush lock, no PMMA (`work/uv_lock/`: uvlock.py, screen2.sh, score.py). PS charged liquid with acrylate-ended
  brushes. Steps: MD equilibration in solvent (600k steps, dt 0.01); UV lock = crosslink every pair with brush overlap
  (h < 2L, spring on the gap); salt (electrostatics off); drying (hard wall at the dry-shell gap, crosslinks shrink
  to it, capillary 20 kT, z-only barostat at ~1 Pa).
  - Lock and salt: the structure is preserved exactly.
  - Screen of dried films (near-cutoff chi_V; peak height along z; shrinkage; residual tension):
    - phi 0.50, L 10, dry gap 6 nm: 5.5 crosslinks per sphere; 0.019, 2.8, -9.3%, 176 kT. C* 23.7 (peak 448 nm,
      violet-blue). Scaled to 218 nm spheres: peak 462 nm, but C* 19.3.
    - phi 0.50, L 10, dry gap 12 nm (thick dry shell): 5.5; 0.017, 3.1, -5.1%, 25 kT. **C* 24.2** (peak 466 nm,
      hue 255°), best at blue hue.
    - phi 0.58, L 5, dry gap 3 nm: 7.0; 0.015, 3.3, -3.5%, 10 kT. C* 22.0. The structure is best, but the higher
      phi raises the red/NIR background.
    - phi 0.50 with L 5 or a 12 nm crosslink threshold: no network, collapse (0.05–0.06). phi 0.55, L 5: only
      2 crosslinks. phi 0.55, L 10: MD unstable (brush over-compressed).
  - Recommended recipe: phi ~0.50 charged liquid (lambda ~30 nm); brushes long enough to bridge the ~18 nm wet gaps
    (L ~10 nm); a dense or gel-like crosslinked shell that stays ~6 nm thick per side when dry; UV lock in solvent;
    then dry. C* ~24 at 466 nm, against MRJ 20.7 and the undried lock 26.3.
  - Meep note: keep 2*half*res an integer. A 4.114 µm cell stalled in the normalisation run.
- Network order metrics of Hemmann et al. (AFM 2026, arXiv:2601.10333; used in arXiv:2608.25900), applied to sphere
  packings as networks (`tools/network_metrics.py`; d = mean bond length). Bonds: MRJ contacts (gap < 2 nm); PACS lock
  brush-overlap pairs (gap < 20 nm); UV thick-shell lock: the actual crosslinks.
  Values for MRJ / PACS lock undried / UV undried / UV dried:
  - Z: 6.6 / 5.3 / 5.5 / 5.5.
  - sigma_r 0.03 and sigma_theta 32° for all; h_phi 0.999 for all.
  - q6: 0.48 / 0.54 / 0.53 / 0.52.
  - r_nn 0.96–0.97 and r_u 1.00–1.04 for all.
  - delta_c: 0.51 / 0.52 / 0.52 / 0.52.
  - alpha_b: 0.49 / 0.17 / 0.20 / 0.17. alpha_v: 1.03 / 1.14 / 1.01 / 1.02.
  - h_b ~0.999 and A_v, A_b ~0.50 for all (isotropic).
  - Rings: s 3.4 / 3.8 / 3.7 / 3.7; r_s 0.34 / 0.38 / 0.37 / 0.37; sigma_rs/r_s ~0.24 for all.
  - Weevil network (2608.25900): Z 3.4, delta_c 0.31, r_s 0.71, alpha 0.95.
  - Misfit chi in nu = d/lambda (0.23–0.53): MRJ vs PACS lock 0.0026; MRJ vs UV dried 0.0016; PACS lock vs UV dried 0.0003.
  - Conclusion: the network metrics barely separate the structures (only Z, ring size/radius, q6 and alpha_b differ).
    Drying leaves them essentially unchanged. The saturation differences track the S(k) peak height and
    long-wavelength chi_V, which these metrics do not capture directly.
- A. graafi (Djeghdi et al., Soft Matter 20, 2509 (2024)): the paper reports no CIELAB values. Spectra digitised from
  Fig. 1b/4 (work/amorphous/beetle/, beetle_colour.py), same colour pipeline as our films (D65-like, 400–780 nm).
  - Measured single scales (Fig. 1b; microspectrophotometer against a silver mirror, so not the same geometry as our
    total R):
    - blue scales: C* 35 (436 nm peak) and 25 (448 nm);
    - cyan: 27;
    - green scales: 26 (508 nm), 13 (542 nm), 14 and 12 (±3, curve tails partly ambiguous).
  - FDTD (Fig. 4):
    - tomogram, no absorber: 37;
    - tomogram + melanin: 25;
    - +20 % scaled: 24;
    - round spheres: 18;
    - MD disordered: 18; MD ordered (strong gravity): 22;
    - experimental blue scale in 4c: 16.
  - Our best: PACS lock 26.3, UV dried 24.2, stealthy 22.8, MRJ 20.7.
- Reaching beetle C* (~35–37) by shifting the peak to ~435 nm (beetle violet scale 436 nm, C* 35).
  - Method: Meep spectra at constant n were rescaled with R(λ) → R(λ/s); spheres and film scaled by s.
  - C* at peak 450 / 435 / 420 nm:
    - Yukawa ideal lock: 34.6 / 39.2 / 39.4.
    - PACS lock: 32.9 / 36.4 / 36.4.
    - stealthy 0.40: 31.1 / 35.7 / 39.3.
    - UV dried g12: 29.0 / 32.4 / 32.7.
    - MRJ: 22.5 / 25.6 / 27.2.
    - T3: 18.5 / 21.2 / 23.5.
  - Required scale s ≈ 0.93: mean PS diameter 210 → ~195 nm (tri-modal 182/195/209 nm). Allow ~1.5 % more because of
    PS dispersion (n ≈ 1.61 at 435 nm, not included in the rescaling).
  - Earlier "218 nm → C* 19.3" was a red shift and is consistent with this.
- Confirmed by a direct Meep run: PACS-lock film scaled by 0.9246 (mean PS diameter 194 nm, 2.7 µm thick), dispersive
  PS (Sellmeier), on glass (glass_PACSlock194disp_PS).
  - Result: C* 38.3, L* 50.8, hue 280°, peak 436 nm; the same 210 nm film had C* 26.3.
  - Prediction from the constant-n rescaling was 36.4, so dispersion adds ~2.
  - Beetle violet scale: C* 35.4, L* 41, hue 280°.
  - Meep: ~54 min per polarisation, 2 in parallel.
- Literature comparison: measured photonic-glass spectra (amorphous/literature/, one folder per paper, compare_colour.py,
  colour_table.txt, literature_vs_sim.png).
  - Coverage: 58 curves digitised from Hwang 2019/2021, Magkiriadou 2014, Yang 2018, Schertel 2019, Xiao 2017,
    Patil 2022 and Vynck 2025.
  - Pipeline check: it reproduces the CIELAB values Hwang 2021 measured for one film (L* 42.8, C* 14.7); we get
    L* 42.8, C* 14.4 from the digitised spectrum.
  - Best direct photonic glasses: C* ≈ 17–24.
    - Yang 2018: SiO2 + PEO, green, 23.8.
    - Magkiriadou 2014: PMMA + carbon black, blue, 21.6.
    - Hwang 2021: PS + carbon black, blue, 20.6.
    - Schertel 2019: PS, 17.2.
    - Same-silica crystals (Yang 2018) reach 43–56.
  - Melanin-core/silica-shell supraballs (Xiao 2017): 52–55 (red/yellow), but relative to a white standard and
    measured on single microspheres. At half the reflectance scale they would give ~42–44.
  - Our simulated MRJ (20.7) matches the best measured blue glasses. PACS lock 210 nm (26.3) and 194 nm (38.3) exceed
    all measured direct glasses and the beetle (35.4).
  - Paywalled papers not included: Iwata/Takeoka 2017, Forster 2010, Park 2014, Goerlitzer 2018.
  - Added after the user uploaded the paywalled papers: Iwata 2017, Forster 2010, Park 2014, Goerlitzer 2018. All four
    give relative (a.u.) spectra only. 107 curves in total.
  - Shape-only chroma: C* after scaling the max in 400–720 nm to R = 0.5 (compare_colour.py C5;
    colour_table_shape.txt; literature_vs_sim_shape.png).
    - Beetle violet scale: 40.6.
    - Our PACS lock 194 nm: 37.8.
    - Iwata 2017 (190 nm SiO2, ~1.1 µm on black quartz, UV peak ~375 nm): 37.3.
    - Park 2014 (green capsules): 32.8; Yang 2018 (glass + PEO): 32.0; Magkiriadou 2014: 30.7.
    - Our PACS lock 210 nm: 26.8; Hwang 2021: 23.1; our MRJ: 21.1; Schertel 2019: 19.4; Forster 2010: 13.9.
  - Experimental MRJ photonic glass: none found with a measured spectrum. Closest is Forster 2010: films at
    φ ≈ 0.46–0.54, but SAXS compared with simulated jammed packings at φ = 0.63. Demirörs 2024 (Soft Matter,
    electrophoretic deposition): faster, more jammed deposition lowered saturation.
- Thickness series, PACS lock at 194 nm, dispersive PS, on glass (block thickness 1.0 / 1.5 / 2.0 / 2.96 µm; script
  amorphous/thickness_series.sh; files glass_PACSlock194t*_PS).
  - Total-R C*: 23.4 / 32.8 / 36.5 / 38.3. Peak R: 0.31 / 0.39 / 0.45 / 0.51.
  - Red background (650–750 nm) stays ~0.09–0.10 at every thickness. Two-thirds of it is specular reflection from the
    film interfaces (0.06–0.075); the diffuse part is only 0.024–0.036. Thinning cuts the peak but not the background:
    the optimum is ≥2 µm, unlike Iwata's 1–2 µm.
  - Diffuse-only colour (the geometry Iwata measured, specular excluded):
    - C*: 33.5 / 39.4 / 43.3 / 44.5; shape-only C*: 42–47 (Iwata 37.3, beetle 40.6).
    - For reference, diffuse-only C* and red diffuse background: PACS lock 210 nm 31.1 / 0.044, MRJ 210 nm 25.8 / 0.083.
      The charged-liquid structure halves the diffuse background compared with MRJ.
  - Remaining lever: suppress the specular interface reflection (matte or graded top surface, or view off-specular).
- Illumination side (194 nm PACS lock, dispersive PS, 2.96 µm; surface_series.sh, glass_PACSlock194airA_PS):
  - Light from the free (air) surface, transmitted light lost (ideal black backing): C* 46.1, L* 41.0, hue 283°,
    peak 0.43 at 442 nm. Red specular falls to 0.013 (vs 0.064 from the glass side); diffuse 0.030.
    R + T = 0.994–0.999.
  - The specular background is a glass-side effect. Practical geometry: film on a black absorber, viewed from the
    film side, as in the beetle.
  - Variants B/C (`--n-back 1.26`, and the same with a 300 nm graded top) are INVALID: R + T ≈ 0.64–0.76.
    Quarantined in optics/invalid/. The option is flagged as unvalidated in meep_film_RT.py.
- Report for the manuscript: amorphous/REPORT_bioinspired_photonic_glass.md.
- Resolution convergence (point 1): Tidy3D cross-check of glass_PACSlock194airA (light from air, ideal black
  backing). Dispersive PS; files optics/tidy3d/PACSlock194air_s{20,30}_{x,y}*; billed 5.55 FlexCredits.
  - C*, x polarisation: Meep res 40 (25 nm grid) 47.2; Tidy3D 20 steps/λ (~12.5 nm) 48.1; Tidy3D 30 steps/λ (~8 nm) 47.9.
  - C*, polarisation-averaged: Meep 46.1, Tidy3D s20 47.1.
  - Peak 442 / 440 nm, R 0.45 / 0.44.
  - Mean |ΔR| 400–780 nm: Meep vs Tidy3D 0.010; Tidy3D s20 vs s30 0.003.
  - Conclusion: Meep res 40 is converged to ~1 C* unit (slightly conservative). Tidy3D runs hit their time cap
    (residual field 5e-4), so they carry small ripples; the comparison is unaffected.
  - Tidy3D script: added --index TYPE=PS (Sellmeier). Use --run-time-factor 500 for these films.
  - Figure: optics/convergence_PACSlock194air.png.
- Angle dependence (point 2): Tidy3D, td.FixedAngleSpec (new --angle option in tidy3d_film_RT.py), incidence
  plane x-z, s/p averaged, 20 steps/λ. Same 194 nm film, light from air, ideal black backing. Billed 18.82 FlexCredits.
  - Bare glass at 45°: R_p 0.0083 (Fresnel 0.0085), R_s 0.091 (Fresnel 0.092).
  - Results by angle:
    - 0°: C* 47.1, peak 435 nm.
    - 30°: C* 45.1, peak 432 nm.
    - 45°: C* 43.4, peak 426 nm, hue 286 → 284°.
  - Peak shift −2 % at 45°. A Bragg stack with n_eff 1.26 would shift −17 % (to ~360 nm).
  - At 45° the red specular rises 0.012 → 0.023; diffuse-only C* is 48.5 / 47.1 / 46.2.
  - Files: optics/tidy3d/PACSlock194air_s20_a{30,45}_{x,y}*, optics/angle_PACSlock194air.png.
- Ensemble (point 3): charged_lock/ens/realise.sh <seed> mc|md (same recipe as A/B; seeds 2–4) → ens/s*/locked_slab.gsd.
  - S_V peak 4.02/4.10/4.14/4.02 for s1–s4.
  - Tidy3D, 20 steps/λ, light from air, s/p averaged: C* 47.1/48.5/44.7/46.4, mean 46.7 ± 1.6; peak 437 ± 3 nm;
    L* 39.4 ± 0.3.
  - Billed 5.07 FC. Figure: optics/ensemble_PACSlock194air.png.
- Correction: the tri-modal 195/210/225 nm (1:2:1) size distribution has s.d. 4.9 %, not 7 %; ±7 % is the step between
  sizes. The beetle has 12 % (218 ± 26 nm).
- Size dispersity (point 5): make_yukawa.py --dist gauss --poly <s.d.> (truncated at 2.5 s.d., labels L98/L105/L112);
  ens/realise.sh with DIR=g08 / g12. Actual s.d. 7.6 % and 11.4 %; mean r 105 nm, scaled to 194 nm mean diameter.
  - S_V peak 4.02 / 3.68 / 3.15; S(q at 700 nm) 0.065 / 0.093 / 0.155.
  - Tidy3D, light from air, ideal black backing, C*:
    - s.d. 4.9 %: 47.1, peak 435 nm.
    - s.d. 7.6 %: 42.1, peak 440 nm.
    - s.d. 11.4 %: 35.2, peak 428 nm, hue 273°, L* 43.
  - At the beetle's dispersity (12 %) the arrested liquid gives exactly the beetle's C* (35.4).
  - Billed 3.40 FC. Figure: optics/polydisp_PACSlock194air.png.
- --n-back fixed (block overhung cell bottom; Meep wraps geometry in z). Validated, see optics/invalid/README.md.
- Backing medium (point 6): Tidy3D, realisation s1, light from air, film on a lossless substrate whose transmitted
  light is absorbed (black glass ≈ lossless n 1.5 for R). Billed 3.46 FC. Figure: optics/backing_PACSlock194air.png.
  - Air behind (ideal black): C* 47.1, red specular 0.012.
  - n 1.26 behind (index-matched): C* 45.3, red specular 0.033.
  - n 1.5 behind (black glass): C* 40.1, red specular 0.062, L* 42.6.
  - Diffuse-only C* 48.5 / 51.1 / 51.4. R + T = 0.998–0.999.
  - Why the specular part grows: the spheres touch the flat substrate only at points, so a low-φ (almost air) layer
    forms next to it. A glass backing then reflects roughly like an air/glass interface (~0.04) plus interference.
  - A low-index or graded black backing (e.g. a porous black coating) is best.
- Dried UV lock at 194 nm (point 7): uv_lock/g12_slab.gsd (dry gap 12 nm, 4613 PS, 2.70 µm at the 194 nm scale).
  Tidy3D, light from air, ideal black backing: C* 41.3, L* 40.7, hue 286°, peak 428 nm, R 0.39; red specular / diffuse
  0.013 / 0.031. Against the wet PACS lock s1: 47.1. Billed 1.69 FC. Figure: optics/UVdry194_vs_wet.png.
  - Session Tidy3D total for points 1–7: 38.0 FC.
- A. graafi raw data (point 4; archive copied to beetle/raw/, 768 files; "Schumi's beast" = A. graafi).
  - Spectra:
    - The Fig. 1b blue curve is Agraafi_Schumi/OpticalSpectra/Reflection/Agraafi/AllSpectra/scale_Reflection_04 (2).txt
      (Oct 2021): C* 35.3, L* 41.2, hue 280°, 435 nm, R 0.33. The digitised value (35.4) is confirmed.
    - Scale-to-scale spread:
      - Other 2021 blue-violet scales: 32.3, 24.6.
      - Nov 2022 blue set (43 spectra): median 23.7, best 32.7.
      - Nov 2022 green set (39 spectra): median 17.1, best 28.6.
    - Fig. 1b shows the best scale; a typical blue-violet scale is C* 25–32.
    - Scripts: beetle/read_raw_spectra.py, beetle/read_fig.py (reads MATLAB .fig).
    - The paper's FDTD tomogram curve (paper/Matlab/FDTD_tomo_all.fig, 'vox15 RI=1.56') gives C* 36.9.
  - Structure: tomogram sphere list excel/3Dparticle_analysis.csv (1281 spheres; vox18 scale, ×15/18 for vox15,
    d 210 nm). Watershed size s.d. 5.8 % (SAXS: 12 %); φ_interior 0.55; segmented spheres overlap ~10 nm.
  - beetle/beetle_structure.py uses a windowed, non-periodic S_V(k). Same 12×13×8 d blocks for all; values are
    lower than in the periodic analysis but comparable to each other:
    - beetle: S_pk 2.34 at kd 7.5, FWHM 1.3, S(kd<2) 0.125;
    - PACS lock s1: 3.13 at 6.9, 1.0, 0.034;
    - PACS 11.4 %: 2.75, 1.0, 0.035;
    - frozen Yukawa: 3.37, 1.0, 0.031;
    - MRJ: 2.80 at 7.6, 1.2, 0.043.
  - The beetle's first peak is lower and broader than all synthetic structures, sits at the denser MRJ-like position,
    and its long-wavelength fluctuations are 3–4× higher. Figure: beetle/beetle_SV_vs_sim.png.
- Beetle tomogram through our optics: beetle/agraafi_tomo_spheres.gsd (1281 spheres, vox15 scale d 210 nm, n 1.56,
  no melanin). Light along the tomogram y axis, film 2.95 µm, lateral cell 2.76 × 1.91 µm (non-periodic block, so
  seams at the cell edges). Tidy3D, light from air, ideal black backing. Billed 0.41 FC.
  - Result: C* 21.6, L* 58.8, hue 241°, peak 471 nm (broad), R 0.45; red diffuse 0.111, ~4× our films.
  - Hue-matched (peak moved to 435 nm): C* 28.3, within the typical measured scale range (25–32), below the best
    scale (35.3).
  - Their own voxel FDTD (vox15, n 1.56) gave 36.9. Possible reasons: voxel vs overlapping-sphere model, edge seams,
    and differences in illumination/thickness.
  - Figure: optics/beetle_vs_sim_optics.png.
- Seam control: beetle/pacs_block_like_tomo.gsd. PACS s1 block (1210 PS + 1209 partners) cut to the tomogram size
  (2.76 × 1.91 × 2.95 µm), d 210 nm, all n 1.56, non-periodic edges. Tidy3D, light from air, black backing. Billed 0.41 FC.
  - Result: C* 33.0, peak 455 nm, red diffuse 0.048; hue-matched (peak at 435 nm) 39.6.
  - Same conditions, beetle: 21.6 / 471 nm / 0.111 / 28.3.
  - So the seams cost the PACS film ~7 C* but do not explain the beetle gap. On identical blocks the arrested liquid
    beats the beetle packing by ~11 C* (hue-matched), with less than half the red background.
  - Figure: optics/beetle_vs_PACS_sameblock.png. Session Tidy3D total: 38.8 FC.
- Voxel tomogram (final_binary watershed mask, 187×128×201 at 15 nm, φ 0.485): beetle/agraafi_tomo_voxels.npz.
  Run with tidy3d_film_RT.py --voxels (new; CustomMedium). Note: the script's _sim.json record omits the voxel array;
  the uploaded task is built in memory and is correct (checked with plot_eps: tidy3d/Agraafi_voxel_eps.png).
  Billed 0.42 FC.
  - Optics: C* 27.5, L* 44.5, peak 455 nm, R 0.31, red diffuse 0.041; hue-matched 33.1 (best measured scale 35.3,
    authors' FDTD 36.9).
  - The sphere model (21.6 / 28.3, red diffuse 0.111) was biased low by overlapping fitted spheres.
  - Same-block PACS: 33.0 / 39.6, red diffuse 0.048. On structure alone the arrested liquid gains ~6.5 C* units,
    all from a stronger peak (R_pk 0.45 vs 0.31); the red background is equal.
  - Voxel scattering intensity (beetle/voxel_SV.py): beetle peak 0.6× PACS, FWHM 1.9 vs 1.1; at k·d 4.7 (red
    backscatter) the ratio is 0.86.
  - Figures: optics/beetle_voxel_vs_sphere.png, beetle/beetle_voxel_SV.png. Session Tidy3D total: 39.2 FC.
- UV extension (Tidy3D 300–800 nm, 15 steps/λ at 300 nm = same grid; tidy3d/PACSlock194air_UV_*; billed 1.24 FC;
  figure optics/UV_PACSlock194air.png).
  - Peak 442 nm, R 0.42. Dip 381 nm, R 0.29. Then a steep diffuse rise: 0.45 at 330–360 nm, 0.58 at 300–330 nm.
    Specular < 0.004.
  - The visible C* is unaffected.
  - Size-scaled estimates: peak 500 nm → C* 28; 550 nm → 14 (cyan); 600 nm → 22 but purple. The UV multiple-
    scattering rise moves into the blue.
  - Green/red films need a short-wavelength absorber (melanin-like).
  - Session Tidy3D total: 40.5 FC.
- Red glass (d 281 = s1 slab --unit 0.0013392, 3.9 µm, air, black backing, x pol, s15).
  - Screening: undyed C* 27 / hue 306°; DR1 (tools/dye_fit.py, --dye KMAX, 5 Lorentz poles) k 0.01/0.03/0.06 → C* 33/36/35, hue 340–357°.
  - Diffusive law R = R0·exp(−√(4πk/λ · 5.0 µm)) fits all runs; offline design in tools/absorber_design.py.
  - Ideal edge absorber (k 0.05, 400–580), split runs: --medium media/PS_edge580_k0.05_redside.json
    (610–800, 23 steps/λ = same grid) and _blueside.json (400–610).
    - Joined spectrum: optics/red281_edge580_joined_x.csv.
    - Result: C* 54.1, L* 31.5, hue 12°, peak 639 nm, R 0.44. Effective edge ~605–610 nm, because the blue-side
      pole absorbs up to 610 nm.
  - Billed: screening 3.24, edge 3.20. Session Tidy3D total: 46.9 FC.
  - New script option: tidy3d_film_RT.py --medium FILE (any Tidy3D medium JSON for TYPE=PS).
- CdSSe red glass (x 0.3, 15 vol% MG in PS; tools/cdsse.py; media/PS_CdSSe_x0.3_f0.15_{redside,blueside_p4}.json).
  - Red side 620–800 (24 steps/λ) is OK.
  - Blue side 400–620: false absorption of ~45 % at 600–620 nm. Not a shutoff problem: rerun with the new
    --shutoff 1e-8 is identical. A flat-slab test (tools/tidy3d_slab_test.py, 0.025 FC) shows FDTD absorption
    10× the TMM value at the edge.
  - Provisional colour: C* 39–43, hue 1–6°, peak 655 nm, red tail R 0.22.
  - Billed 6.3 FC (+0.03 slab). Session total ~53.2 FC.
  - Lesson: check fitted media with the slab test before film runs.
- CdSSe d 265 (--unit 0.0012629).
  - Slab tests passed (0.05 FC).
  - Runs:
    - lossless540 (540–800, 21 steps/λ): billed 2.96;
    - blue575_p5 (400–590, shutoff 1e-7): billed 1.41.
  - Law calibrated on the overlap: L_p = 9.9 µm (rms 0.007). Joined spectrum: optics/red265_CdSSe_joined_x.csv.
  - Result: C* 48.1, hue 17°, peak 639 nm.
  - Session Tidy3D total: ~57.6 FC.
- CdSSe d 265, y pol: billed 4.40 (L_p 9.1 µm). Polarisation-averaged: C* 47.6, L* 40.8, hue 17°, peak 638 nm.
  Files: optics/red265_CdSSe_joined_polavg.csv; figure optics/red_CdSSe265_swatches.png (updated).
  Session Tidy3D total: ~62.0 FC.
- Flat controls (TMM, same CdSSe): per area (1.73 µm, 15 %) C* 11.1, hue 42°; per volume (3.69 µm, 7.0 %) C* 10.8, hue 40°,
  on a black backing (air behind). On a white diffuse backing (crude): C* 76–79, hue 47°.
  Glass: 47.6 / 17°. Figure: optics/red_CdSSe_glass_vs_flat.png. No FC.
- β-carotene (tools/bcarotene.py; ε digitised from the user's spectrum; k_max 0.0113/wt%). Offline law:
  d 270 nm → 3 wt% C* 45 / hue 72°; 5 wt% C* 57 / 74°. Orange, not red (edge 530 nm).
  Figure: optics/bcarotene_glass_offline.png. No FC.
- Macrolex Red EG (tools/macrolex.py, from the LANXESS 2 mm PS curves). Edge k/wt%: 580 nm 1.2e-4, 600 nm 1.2e-5.
  - Offline, d 281 nm: 5 wt% → C* 41 / 20°; 10 wt% → 50 / 32°.
  - Red, Cd-free. Loading far above normal solvent-dye use.
  - Figure: optics/macrolex_glass_offline.png. No FC.
- PR 254 (tools/pr254.py; shape from Jeong 2009 Fig. 1, digitised to media/nk/pr254_digitised.csv). Edge 590 nm.
  - Offline, d 281 nm: k_band 0.05 → C* 48–50 / 19°; k_band 0.1 → 56–59 / 28°.
  - Absolute loading unknown; probably a few vol%.
  - Figure: optics/pr254_glass_offline.png. No FC.
- PR 254 FDTD (d 270 = --unit 0.0012868; k_band 0.05).
  - Media: PS_PR254_k0.05_abs590_p6 (400–600) and _lossless575 (575–800, 22 steps/λ). Slab tests passed.
  - Law: L_p 7.4 / 6.8 µm (x / y); the lossless pole-tail k is subtracted.
  - Pol-avg: C* 49.7 (tail absorbing) / 52.7 (tail = scattering), hue 23°, L* 35–36, peak 637–641 nm.
  - Billed 8.18 FC. Session Tidy3D total: ~70.2 FC.
  - Figure: optics/red_glasses_FDTD_comparison.png.
  - KK fix in pr254.nk_sphere: principal value on a symmetric grid (the first version had a spike at 500 nm).
- Literature benchmark (report §4.20). Sources: Jacucci 2020 SI Table S1 (xy); Jeon 2026 Fig. 6B (xy digitised) and
  Fig. 6C (red spectrum digitised → optics/lit_jeon2026_fig6C_red_digitised.csv).
  - Purity (Jacucci definition): ours PR254 0.67–0.69, CdSSe 0.54; Jacucci best 0.63 (orange).
  - Jeon plots 0.94, but its own spectrum gives 0.31–0.59.
  - film_colour.py vs tabulated CIE+D65 (colour-science, installed only in the job tmp dir): ΔC* ≤ 1.1, Δh ≤ 2°.
    The analytic CMF is bad above 650 nm, so don't draw the locus with it.
  - Figure: optics/red_glasses_vs_literature_CIE.png.
- 16 Dec 2026: film_colour.py now uses tabulated CIE 1931 2° + D65 (tools/cie1931_2deg_D65.npz, 380–780 nm, 1 nm).
  - No new dependency; works in the pacsim and tidy3d envs. Same interface (L, cmf, illum, xyz, lab, srgb, W),
    but L is now 380–780 nm in 1 nm steps.
  - Matches colour-science to 0.00. Earlier numbers (analytic fit) differ by ≤ 1.1 C*, ≤ 2° hue.
  - Old version: kept only in the job tmp dir, not in work/.
- 16 Dec 2026: all colour values in the REPORT were recomputed with the tabulated CIE 1931 + D65 (scripts and old-vs-new
  listings in amorphous/recolour/; pre-change report: recolour/REPORT_before_recolour.md).
  - The old code reproduced every quoted value, which confirms the file mapping.
  - Typical shifts: blue films −0.5 to −1.1 C*, hue −2°; reds +0.5 to +1.1 C*.
    Key values: PACS lock s1 47.1 → 46.0; ensemble 46.7 ± 1.6 → 45.6 ± 1.5; beetle benchmark 35.4 → 34.8;
    MRJ 20.7 → 20.9; CdSSe 47.6 → 48.5; PR254 49.7/52.7 → 50.8/53.8.
  - Numbers earlier in THIS file and the legends of older figures still carry the old values.
  - literature/colour_table*.txt regenerated; the old ones are *_wyman.txt.
- Manuscript draft (16 Dec 2026). Files in amorphous/manuscript/: main.tex, si.tex, refs.bib, figures/, and PhotonicGlass_overleaf.zip.
  - PNAS class used when pnas-new.cls is present; otherwise pnas-fallback.tex.
  - Code + data release: release/photonic-glass-arrested-liquids/ (10 MB), built by release/assemble.py.
    - All figures regenerate pixel-identically from it.
    - Not yet a git repository and not pushed.
  - New: tools/join_split_runs.py. Reproduces red265_CdSSe/red270_PR254 joined spectra exactly.
  - Attribution fix: literature/yang2018 is Lee, Kim, Kim & Stone, arXiv:1810.06400 (not "Yang").
- 16 Dec 2026, PR 254 tail fix (tools/pr254.py): beyond 604 nm the absorbing tail is one exponential (decay 27 nm, fitted
  to the 604–642 nm points) instead of interpolation to T = 100 % (dip at 675 nm, floor beyond 700 nm). Rejoined with
  join_split_runs.py (no FC): C* 50.8 → 51.3 (absorbing tail), 53.8 unchanged (scattering tail), purity 0.67–0.69.
  Fig. 6A now dashes the saturated band (k set to k_band) and dots the scattering-tail bound.
- 16 Dec 2026, PR 254 vs patent data: EP1411092 B1 Fig. 4 (0.62 um film, 50 wt% PR 254 in methacrylic resin) digitised to
  tools/media/nk/pr254_epo_fig4_F2.csv (check: max edge slope 0.063 A/nm at 575-580 nm vs 6.16 %A/nm stated). Real band
  is structured (510/560 nm peaks) and much weaker in the blue than the capped model. Offline (law, ~3.5 C* below FDTD):
  same k_peak 0.05 -> C* 44-48.5, h 1-4 deg; k_peak 0.12 -> 49-57, h 13-16 deg. Decision (U. Steiner): keep Fig. 6 as is
  until he has measured the PR 254 absorption himself; then refit and rerun.
- Paper redo, φ 0.45 partner lock (+40 mV), 18 Dec 2026: phi045/ (slabs/, t3d/jobs*.txt), colours in paper_figs_v2/results_v2.json.
  - Main batch billed 46.3 FC.
  - Green glass, real absorber: CdS 15 vol% (Maxwell-Garnett in PS; tools/cdsse.py with x = 0); d 233 nm in the unit convention, 228 nm film mean (--unit 0.0011074).
    - Media: tools/media/PS_CdS_f0.15_abs580_p5.json (400–580) and PS_CdS_f0.15_lossless500.json (500–800);
      fits from phi045/green/cds_media.py. Slab tests pass below 520 nm.
    - The absorbing film run has spurious loss above ~525 nm: abs/lossless levels off at 0.6 where real k < 1e-4.
      So join at 515 nm, with Lp fitted on 500–515 nm (5.1–5.2 µm): `join_split_runs.py cds_green`.
    - Result: C* 60.8, L* 59.5, hue 112° (yellow-green), peak 551 nm. C* 58.6–61.5 for Lp 4–10 µm.
    - Without an absorber: C* 24.1, hue 186° (cyan). Billed ~9.5 FC.
    - Figure: paper_figs_v2/green_check.png.

## Non-toxic green absorbers, offline screen (19 Dec 2026)
- phi045/green_dyes/screen.py (+ fig.py -> green_absorber_screen.pdf): offline model of sizeopt/offline_size.py, no FDTD.
- Lutein: work/tools/lutein.py, Zscheile 1942 specific absorption (Waterloo NPSG table, media/nk/), exp tail >520 nm, optional red shift.
- BiVO4: no n,k retrieved (RSC/Binghamton 403); modelled as CdS edge shifted to 2.45 eV + constant sub-gap k (free).
- Result (green hue window, best d): lutein 2 wt% C* 67 (64 with +8 nm shift), 1 wt% 57, 5 wt% 81 (model untested at high k);
  BiVO4 15 vol% 63-65 if sub-gap k <= 1e-3, 57 at 0.01, 45 at 0.056; beta-carotene 3 wt% 53; CdS 15 vol% 63 (FDTD 60.8).

## PR 254 red tail from CHSOS Pigments Checker (21 Dec 2026)
- Source: chsopensource.org PR 254 page (Kremer 23180 swatch), two reflectance images (Gorgias 350–950, GorgiasUV 200–1250);
  digitised by pr254_exp/chsos/trace.py (grid-calibrated) -> chsos_pr254_R_{vis,fors}.csv.
- Kubelka-Munk (km.py), plateau scaled to R_inf 0.8–0.95: red-side absorption decays with 9–10 nm (both scans), i.e. close to the
  old 'scat' bound, not the 27 nm 'abs' tail. Shape saved as tools/media/nk/pr254_chsos_km_shape.csv; tools/pr254.py tail='chsos'.
- Offline (calibrated; reproduces FDTD abs 49.8/49.7, scat 51.8/51.9): chsos tail C* 52.4 h 28 at d 270; best d 280 → 54.0 h 26.
- Still unverified: band strength (k_band) and the blue side of the band (patent EP1411092 shape gave lower C*). Needs U.S. measurement.

## Near fields: liquid vs lock vs MRJ (21 Dec 2026; SI Fig. S3)
- Tidy3D field runs p45_mrj_field_x, p45_lock_s1_field_x (billed 0.927 + 0.823 FC) plus the earlier phiscan0.30_field run;
  `phi045/nearfield/nearfield_compare.py` (tidy3d env) -> nearfield_compare.json, FigS_nearfield.pdf.
- |E0|^2 from the zero-order transmitted field (|<E>_xy|^2 = T_spec |E0|^2); constant over wavelength within a run.
  Surface distance = min over 12 nearest centres (nearest centre fails with partner particles).
- At the peak: mean |E|^2 in film 1.95 / 2.24 / 2.54 (liquid / lock / MRJ); top/bottom-quarter ratio 2.0 / 1.6 / 1.5;
  trapped (k0 < k_par < 1.45 k0) fraction at mid-depth 0.47 / 0.52 / 0.60. 650 nm lock field dominated by trapped
  light (cell-dependent), so only peak wavelengths are shown.

## Lutein, olive-oil spectrum (22 Dec 2026)
- Bernstein et al., Vision Res. 50, 716 (2010), Fig. 2 (red), digitised by eye from the user-supplied image ->
  work/tools/media/nk/lutein_bernstein2010_oliveoil_norm.csv; lutein.k(..., source='oil') scales it to Zscheile's peak 254.
- Offline (green_dyes/screen.py): 1/2/3 wt% -> C* 55/67/74 (d 240-245, h 122/110/107); Zscheile solution within 1.5.
  In SI "Offline predictions", Fig. S4A curve, one main-text sentence.
- FDTD (22 Dec 2026): media phi045/green/lutein_media.py (KK dn incl., 6 poles abs 400-560, lossless 500-800), jobs
  phi045/t3d/jobs_lutein.txt, --unit 0.0011665 (d 240 nm film mean, CdS convention 228). Billed 4.41 FC (x+y).
  Absorbing run has the same spurious loss as CdS (1-R-T 0.37-0.39 at 550 nm, fitted k < 4e-5) -> join 510 nm, Lp on
  495-510 (5.4-5.5 um): join_split_runs.py lutein_green -> optics/p45green_lut2_joined_polavg.csv.
  C* 67.8, L* 60.7, h 110, peak 548 (66.8-68.6 over windows; offline 66.6). In main text, SI sec:green, Fig. S4A.
- Why organics beat QDs (22 Dec 2026): sphere n 1.73 (CdS/CdSSe 15 vol% MG) vs 1.60-1.64 (lutein, PR254) -> lower blue
  background (425-500 nm: lutein 0.026-0.037, CdS 0.039-0.058); swapping CdS 400-500 nm for lutein: C* 60.8 -> 65.5 (4.7 of 7).
  Edge widths k 0.01 -> 1e-4: CdS 36, lutein 31, CdSSe 45, PR254 83 nm (so edge sharpness is not the reason for red).

## Angle-resolved colour, directional light (22 Dec 2026; no FC)
- phi045/angular/angular.py + fig_angular.py -> paper_figs_v2/FigS_angular.pdf. Saved diffraction orders (Rd) of s1-s4
  (normal) and s1 at 45 deg; per-order power relative to a Lambertian white ((1/pi)(lam/L)^2 per order), binned by
  alpha = angle from backscatter; specular excluded; 0-10 deg dropped (no orders beyond ~620 nm in a 3.6 um cell).
- Normal incidence, alpha 10-20 ... 70-85: C* 46 48 55 62 62 55 48 (s.d. 2-5); hue 277 282 287 293 295 291 289.
  45 deg incidence follows the same curve vs alpha -> colour set by the scattering angle, as for an isotropic structure.
  Spectral maximum ~475 nm (10-20) -> ~425 nm (70-85). Hemispherical: C* 52, h 289.
