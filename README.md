# Sparse photonic glasses: code and data

Code and data for

> U. Steiner, "Sparse photonic glasses rival the colour saturation of opals without iridescence" (submitted, 2026).

The repository contains all code used in the paper and the data needed to redraw every figure:

- the generators of the sphere packings (maximally random jammed, stealthy hyperuniform, charged liquid);
- the arrest of the charged liquid by oppositely charged partner particles (PACSim molecular dynamics), the UV
  crosslinking of the brushes and the drying model (OpenMM);
- the FDTD drivers (Tidy3D; Meep for cross-checks and films on glass), the absorber models and the split-run method;
- the colour calculation and the structure metrics;
- the digitised literature spectra;
- one script per figure, with the spectra, summaries and structures the scripts read.

This code is archived on Zenodo: [10.5281/zenodo.25585126](https://doi.org/10.5281/zenodo.25585126) (all versions).
The structures of all simulations, the full FDTD run definitions, the near-field monitors of Fig. S3 and the PACSim
run records are in a separate Zenodo dataset ([10.5281/zenodo.25585184](https://doi.org/10.5281/zenodo.25585184)), together with Dataset S1.

## Figures

Redraw all figures with `sh make_figures.sh` (a few minutes; outputs in `amorphous/paper_figs_v2/`).

| figure | script (in `amorphous/paper_figs_v2/` unless stated) |
|---|---|
| Fig. 1 | `fig1.py` (3D view from `render_tomo3d.py`) |
| Fig. 2 | `fig3_structures.py` (3D views from `render_structs3d.py`; structure factors from `cache_sv_v2.py`) |
| Fig. 3 | `fig4_colour.py` |
| Fig. 4 | `fig5_beetle.py` |
| Fig. 5 | `fig6_colours.py` |
| Fig. S1 | `figS2.py` |
| Fig. S2 | `figS3.py` |
| Fig. S3 | `amorphous/phi045/nearfield/nearfield_compare.py` (redrawn from the stored field sections `nearfield_slices.npz`; the full analysis needs `nearfield_monitors.zip` from Zenodo and the optics environment) |
| Fig. S4 | `figS4.py` |
| Fig. S5 | `fig_phi_opt.py` |
| Fig. S6 | `green_check.py` |
| Fig. S7 | `figS_size_scan.py` |
| numbers in the text | `results_v2.py` → `results_v2.json`; `cache_sv_v2.py` → `sv_summary_v2.json` |
| Dataset S1 | `make_si_3d.py` → `SI_3D_packings.html` |

The script names differ from the final figure numbers because the figures were renumbered during writing.

## Layout

| folder | content |
|---|---|
| `tools/` | Structure generators (`make_mrj.py`, `make_stealthy.py`, `make_yukawa.py`), structure metrics (`structure_summary.py`, `hyperuniformity.py`, `crystallinity.py`), FDTD drivers (`tidy3d_film_RT.py`, `meep_film_RT.py`, `tidy3d_slab_test.py`), absorber models (`cdsse.py`, `pr254.py`, `lutein.py`, `dye_fit.py`) and `join_split_runs.py`, colour (`film_colour.py`, with the tabulated CIE 1931 2° observer and D65 in `cie1931_2deg_D65.npz`). Tidy3D media and optical constants in `media/`. |
| `amorphous/phi_scan/` | Volume-fraction scan of the frozen charged liquid (`prepare.py`, `seeds/prepare_seeds.py`, `realisations.py`, `cstar_fit.py`; results in `summary.json`, `realisations.json`, `cstar_fit.json`). |
| `amorphous/phi_scan/feasibility/` | Arrest by partner particles at different volume fractions (`lock.sh`, PACSim `run.yaml` of every arrest, `lock_slab*.py`, `lock_analyse.py`), the stealthy packing derived from the φ = 0.30 liquid, crystallinity and hyperuniformity checks. `README.md` records the parameters. |
| `amorphous/phi045/` | The use case at φ = 0.45: further realisations and dispersities (`lock_queue.sh`), film slabs (`cut_slab.py`), drying (`dry_partner.py`), Tidy3D job lists (`t3d/`), absorber media (`green/`), size optimisation (`sizeopt/`) and near fields (`nearfield/`). |
| `uv_lock/` | UV crosslinking of the brushes and drying (`uvlock.py`). |
| `charged_lock/` | PACSim run files of the first arrest protocol (φ = 0.50), used for the convergence check. |
| `amorphous/optics/` | Computed spectra read by the figure scripts (Tidy3D `tidy3d/*_RT.csv` with `*_info.json`; Meep `glass_*.npz`; joined spectra of the absorbing films). All spectra are on Zenodo. |
| `amorphous/literature/` | Digitised literature spectra (one folder per paper; `meta.json` gives the source and figure) and `compare_colour.py`. |
| `amorphous/beetle/` | *A. graafi*: tomogram voxel mask and three raw reflectance spectra (see Data provenance). |
| `amorphous/paper_figs_v2/` | Figure scripts, the shared `style.py`, cached structure factors and the numbers quoted in the paper. |

## Installation

Two conda environments are used: one for the structures, colour and figures, and one for the FDTD.

```bash
conda env create -f environment.yml          # numpy, scipy, matplotlib, numba, gsd, openmm
conda activate photonic-glass
pip install git+https://github.com/hocky-research-group/PACSim@8243ab0   # only for the arrest simulations
conda env create -f environment-optics.yml   # tidy3d, meep (FDTD only)
```

Tested with Python 3.12, NumPy 2.5, SciPy 1.18, Matplotlib 3.11, gsd 5.0, OpenMM 8.6, PACSim commit 8243ab0, Tidy3D 2.13
and Meep 1.36, on macOS (Apple silicon) with OpenMM on the CPU and OpenCL platforms.

## Re-running the simulations

| step | command (examples) | time |
|---|---|---|
| MRJ packing | `python tools/make_mrj.py --help` | minutes |
| charged liquid (Yukawa Monte Carlo) | `python tools/make_yukawa.py --help`; scan set-up in `amorphous/phi_scan/prepare.py` | ~1 h per state |
| stealthy packing | `python tools/make_stealthy.py --help` | ~1 h |
| arrest by partner particles | `amorphous/phi_scan/feasibility/lock.sh` (PACSim stages A and B) | a few hours (OpenCL) |
| drying | `python amorphous/phi045/dry_partner.py --help` | ~1 h |
| UV arrest and drying | `python uv_lock/uvlock.py --help` | ~1 h per variant |
| film slab for FDTD | `python amorphous/phi045/cut_slab.py in.gsd SCALE out.gsd` | seconds |
| Tidy3D film | `python tools/tidy3d_film_RT.py --help` (cloud service; prints a cost estimate before submitting); job lists in `amorphous/phi045/t3d/` | |
| absorbing films | split runs with the media in `tools/media/`, then `tools/join_split_runs.py` (usage in its docstring) | |
| colour of a spectrum | `from film_colour import ...` (see `amorphous/paper_figs_v2/style.py`) | seconds |

Random seeds are fixed and recorded in the run files. Internal units of PACSim: nm, ps, kJ/mol, amu (masses scaled).

## Data provenance and licences

- **Code:** MIT licence (`LICENSE`).
- **Computed structures and spectra:** CC BY 4.0.
- **Literature spectra:** digitised from published figures (sources in each `meta.json`), for comparison only; the figure
  images are not included.
- **Optical constants:** CdS from Treharne *et al.* (via refractiveindex.info, CC0); PR 254, lutein: digitised from the
  sources cited in the paper (see `tools/media/nk/`).
- ***A. graafi* data** (tomogram, raw spectra): from Djeghdi *et al.*, Soft Matter 20, 2509 (2024), doi:10.1039/d4sm00068d.
  Published with the permission of the original authors.
- **PACSim:** Höllmer *et al.*, arXiv:2605.12870, MIT licence. Not included; install it from its repository.

## Citation

See `CITATION.cff`.
