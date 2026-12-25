#!/bin/bash
# core_drift.sh <体系> <重复>...：核心区（resid 20-240）Cα 漂移
source /home/user/miniconda3/etc/profile.d/conda.sh; set +u; conda activate ntmd; set -u
export OMP_NUM_THREADS=2
cd ~/ntmd_runs/A案_MD_batch1 || exit 1
sys=$1; shift
for r in "$@"; do
  D=$sys/r$r; A=$D/ana
  [ -f "$A/core.ndx" ] || python3 make_core_ca.py "$D/npt.gro" 20 240 "$A/core.ndx" > /dev/null
  [ -f "$A/whole.xtc" ] || printf 'Protein\nSystem\n' | gmx trjconv -s "$D/md.tpr" -f "$D/md.xtc" \
      -pbc mol -center -o "$A/whole.xtc" > /dev/null 2>&1
  printf '0\n0\n' | nice -n 10 gmx rms -s "$D/md.tpr" -f "$A/whole.xtc" -n "$A/core.ndx" \
      -o "$A/core2.xvg" -tu ns > /dev/null 2>&1
  python3 - "$A/core2.xvg" <<'PY'
import sys
v=[(float(l.split()[0]), float(l.split()[1])*10) for l in open(sys.argv[1]) if l[0] not in '@#']
n=sum(1 for t,x in v if t<30)
m1=sum(x for t,x in v[:n])/n; m2=sum(x for t,x in v[-n:])/n
print("核心区 Cα 均值 %.3f 漂移 %+.3f" % (sum(x for t,x in v)/len(v), m2-m1))
PY
done
