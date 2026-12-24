#!/bin/zsh
ROOT=${ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}   # repository root
# GPU queue: drying of the phi 0.45 +40 mV lock (seed 1), then UV lock with 17.5 nm brushes (35 nm reach)
cd $ROOT/amorphous/phi045
python dry_partner.py ../phi_scan/feasibility/lock045_rp30_n3_q40/B/final_frame.gsd dry_s1 --g-dry 12 > dry_s1.log 2>&1
until grep -q "^dry:" uv045.log; do sleep 10; done
python ../../uv_lock/uvlock.py ../phi_scan/yk_phi0.45_repel.gsd uv045_b175 --brush 17.5 --h-lock 35 --g-dry 12 > uv045_b175.log 2>&1
echo QUEUE1 DONE
