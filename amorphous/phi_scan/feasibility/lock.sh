#!/bin/zsh
ROOT=${ROOT:-$(cd "$(dirname "$0")/../../.." && pwd)}   # repository root
# PACS partner lock of the phi = 0.30 frozen liquid (same recipe as charged_lock/ens/realise.sh): partners of radius $1 nm,
# $2 per PS sphere: build (neutral partners in the interstices) -> FIRE gap relax -> PACSim A (60k, neutral) -> partners +80 mV -> B (150k).
set -e
PHI=${PHI:-0.30}; pre=lock; [[ $PHI != 0.30 ]] && pre=lock${PHI/./}; [[ -n $TAG ]] && pre=lock$TAG
rp=$1; per=$2; q=${3:-80}; d=${pre}_rp${rp}_n${per}_q${q}; [[ $PHI == 0.30 && $q == 80 && -d lock_rp${rp}_n${per} ]] && exit 0; mkdir -p $d; cd $d
G=$ROOT/amorphous/phi_scan/yk_phi${PHI}_repel.gsd; [[ $PHI == 0.50 ]] && G=$ROOT/mrj/yukawa_d30_repel.gsd; [[ -n $START ]] && G=$START; N=$(python -c "import gsd.hoomd; print(gsd.hoomd.open('$G')[0].particles.N)")
python ../../../../charged_lock/ens/build_ens.py $rp $(( N * per )) 1 $G
python - <<'PY' 2>&1 | grep -v Warn
import sys, numpy as np, gsd.hoomd
sys.path.insert(0,'../../../../tools'); import make_mrj as M
f=gsd.hoomd.open('start_A.gsd')[0]; p=np.asarray(f.particles.position,float); r=np.asarray(f.particles.diameter,float)/2; L=np.asarray(f.configuration.box[:3],float)
x=(p+L/2)%L; x2,U,nc,it=M.fire(x.copy(),r+1.6,L,r.max()+1.6,maxit=50000); x2%=L
f.particles.position=(x2-L/2).astype(np.float32)
with gsd.hoomd.open('start_A.gsd','w') as o: o.append(f)
print('FIRE', it)
PY
mkdir -p A B
sed -e "s/run_steps: 60000/run_steps: 60000/" ../../../../charged_lock/A/run.yaml > A/run.yaml
cp ../../../../charged_lock/B/run.yaml B/run.yaml
cp start_A.gsd A/; (cd A && pacsim-run run.yaml > run.log 2>&1)
QP=$q python - <<'PY'
import gsd.hoomd, numpy as np
f=gsd.hoomd.open('A/final_frame.gsd')[-1]; q=np.asarray(f.particles.charge).copy(); q[np.asarray(f.particles.typeid)==3]=float(__import__("os").environ["QP"])
f.particles.charge=q.astype(np.float32)
with gsd.hoomd.open('B/start_B.gsd','w') as o: o.append(f)
PY
(cd B && pacsim-run run.yaml > run.log 2>&1)
echo done $d
