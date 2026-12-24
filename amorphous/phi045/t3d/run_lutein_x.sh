#!/bin/zsh
ROOT=${ROOT:-$(cd "$(dirname "$0")/../../.." && pwd)}   # repository root
# usage: run_jobs.sh estimate|submit [group ...]   (jobs_lutein_x.txt: group|name|slab|args|pols); max 8 concurrent
mode=$1; shift; groups=($@)
O=$ROOT/amorphous/optics/tidy3d
cd $ROOT/amorphous/optics
while IFS='|' read -r g n s args pols; do
  [[ ${#groups} -gt 0 && ${groups[(Ie)$g]} -eq 0 ]] && continue
  for pol in ${=pols}; do
    while [ $(pgrep -f "tidy3d_film_RT.py" | wc -l) -ge 8 ]; do sleep 5; done
    if [[ $mode == submit ]]; then
      ${TIDY3D_PYTHON:-python} ../../tools/tidy3d_film_RT.py $s ${=args} --pol $pol --out tidy3d/${n}_$pol --submit > $O/${n}_$pol.log 2>&1 &
    else
      ${TIDY3D_PYTHON:-python} ../../tools/tidy3d_film_RT.py $s ${=args} --pol $pol --out tidy3d/${n}_$pol > $O/${n}_${pol}_estimate.log 2>&1 &
    fi
    sleep 2
  done
done < $ROOT/amorphous/phi045/t3d/jobs_lutein_x.txt
wait
