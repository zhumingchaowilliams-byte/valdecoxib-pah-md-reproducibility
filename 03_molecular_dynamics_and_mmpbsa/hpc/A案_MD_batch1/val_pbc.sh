#!/bin/bash
# val_pbc.sh <体系> <重复>...：Val 轨迹 PBC 修正后重算 Cα 与配体 RMSD
source /home/user/miniconda3/etc/profile.d/conda.sh; set +u; conda activate ntmd; set -u
export OMP_NUM_THREADS=2
cd ~/ntmd_runs/A案_MD_batch1 || exit 1
sys=$1; shift
for r in "$@"; do
  D=$sys/r$r; A=$D/ana
  mkdir -p "$A"
  [ -f "$A/whole.xtc" ] || printf 'Protein\nSystem\n' | nice -n 10 gmx trjconv -s "$D/md.tpr" \
      -f "$D/md.xtc" -pbc mol -center -o "$A/whole.xtc" > "$A/trj.log" 2>&1
  printf '0\n0\n' | nice -n 10 gmx rms -s "$D/md.tpr" -f "$A/whole.xtc" -n "$A/comb.ndx" \
      -o "$A/bb2.xvg" -tu ns > /dev/null 2>&1
  printf '0\n1\n' | nice -n 10 gmx rms -s "$D/md.tpr" -f "$A/whole.xtc" -n "$A/comb.ndx" \
      -o "$A/lig2.xvg" -tu ns > /dev/null 2>&1
  python3 - "$A/bb2.xvg" "$A/lig2.xvg" "$A/lig.xvg" <<'PY'
import sys
def rd(fn):
    xs, ys = [], []
    for l in open(fn):
        if l[0] in "@#": continue
        p = l.split()
        xs.append(float(p[0])); ys.append(float(p[1]) * 10)
    return xs, ys
bx, bb = rd(sys.argv[1]); lx, l2 = rd(sys.argv[2]); _, l1 = rd(sys.argv[3])
n = sum(1 for t in bx if t < 30)
m1 = sum(bb[:n]) / n; m2 = sum(bb[-n:]) / n
mean = sum(l2) / len(l2)
sd = (sum((x - mean) ** 2 for x in l2) / len(l2)) ** 0.5
o1 = sum(l1) / len(l1)
print("Cα %.3f 漂移 %+.3f | 配体(未修正) %.3f 范围 %.2f-%.2f | 配体(PBC) %.3f±%.3f 范围 %.2f-%.2f"
      % (sum(bb) / len(bb), m2 - m1, o1, min(l1), max(l1), mean, sd, min(l2), max(l2)))
PY
  echo "完成 $sys r$r"
done
