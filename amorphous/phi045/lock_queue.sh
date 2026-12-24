#!/bin/zsh
ROOT=${ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}   # repository root
# Use-case lock (30 nm partners, 3/PS attempted, +40 mV) on each new phi 0.45 liquid, as soon as its MC is done.
cd $ROOT/amorphous/phi_scan/feasibility
for t in s2 s3 s4 g08 g12; do
  G=$ROOT/amorphous/phi045/liquids/yk045_${t}_repel.gsd
  until [ -f $G ] && grep -q "^wrote" $ROOT/amorphous/phi045/liquids/yk045_$t.log; do sleep 20; done
  PHI=0.45 TAG=045$t START=$G ./lock.sh 30 3 40
done
echo LOCKQ DONE
