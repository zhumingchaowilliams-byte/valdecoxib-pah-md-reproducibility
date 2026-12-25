#!/bin/bash
# pl_mindist.sh：全程蛋白-配体最近重原子距离（判定是否脱出）
source /home/user/miniconda3/etc/profile.d/conda.sh; set +u; conda activate ntmd; set -u
export OMP_NUM_THREADS=2
cd ~/ntmd_runs/A案_MD_batch1 || exit 1
for r in "$@"; do
  D=eto_ca12_wall/r$r; A=$D/ana
  [ -f "$A/prot_lig.ndx" ] || exit 1
  [ -f "$A/pl_mindist.xvg" ] || printf 'Prot\nLIG\n' | nice -n 10 gmx mindist \
      -s "$D/md.tpr" -f "$D/md.xtc" -n "$A/prot_lig.ndx" -od "$A/pl_mindist.xvg" -tu ns > /dev/null 2>&1
  python3 - "$A/pl_mindist.xvg" "$r" <<'PY'
import sys
v=[float(l.split()[1])*10 for l in open(sys.argv[1]) if l[0] not in '@#']
print("r%s 蛋白-配体最近距离 均值 %.2f 最小 %.2f 最大 %.2f 超过 5 A 的帧 %d/%d"
      % (sys.argv[2], sum(v)/len(v), min(v), max(v), sum(1 for x in v if x>5), len(v)))
PY
done
