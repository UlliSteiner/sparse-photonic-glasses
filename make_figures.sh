#!/bin/sh
# Redraw every figure of the paper and the SI from the stored structures and spectra (a few minutes).
# Run from the repository root in the photonic-glass environment. Fig. S3 is redrawn from stored field sections; its full
# analysis needs the near-field monitors from Zenodo (nearfield_monitors.zip) and the photonic-glass-optics environment.
set -e
cd amorphous/paper_figs_v2
python cache_sv_v2.py            # structure factors of the GSD structures -> sv_cache_v2.npz (also included)
python render_tomo3d.py          # 3D views used in Figs. 1A and 2A
python render_structs3d.py
for f in fig1 fig3_structures fig4_colour fig5_beetle fig6_colours figS2 figS3 figS4 fig_phi_opt green_check figS_size_scan; do
  python $f.py
done
python results_v2.py             # numbers quoted in the text -> results_v2.json
python make_si_3d.py             # Dataset S1 (SI_3D_packings.html)
(cd ../phi045/nearfield && python nearfield_compare.py)   # Fig. S3: from the stored field sections unless the monitors are present
