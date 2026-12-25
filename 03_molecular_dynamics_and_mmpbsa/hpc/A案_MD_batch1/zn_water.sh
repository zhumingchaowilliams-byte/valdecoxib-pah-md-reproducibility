#!/bin/bash
# zn_water.sh <体系目录> <重复> [traj]
# 生产期 Zn 与最近水氧距离；em/nvt/npt 阶段 Zn–O1/O2 变化
source /home/user/miniconda3/etc/profile.d/conda.sh; set +u; conda activate ntmd; set -u
export OMP_NUM_THREADS=2
cd ~/ntmd_runs/A案_MD_batch1 || exit 1
D=$1/r$2; TRJ=${3:-$D/md.xtc}
A=$D/ana; mkdir -p "$A"

[ -f "$A/zn_water.ndx" ] || python3 mk_zn_water_ndx.py "$D/npt.gro" "$A/zn_water.ndx"

# 各阶段 Zn–O1/O2
python3 - "$D" <<'PY'
import sys, subprocess
D = sys.argv[1]
for st in ("em", "nvt", "npt"):
    import os
    g = os.path.join(D, st + ".gro")
    if os.path.exists(g):
        print("STAGE", st, end=" ")
        out = subprocess.run(["python3", "fs2.py", g], capture_output=True, text=True).stdout
        lig = [l for l in out.splitlines() if l.startswith("LIG") and (" O1 " in l or " O2 " in l)]
        print("; ".join(lig) if lig else "no O1/O2")
PY

# 生产期最近水氧
printf "ZN\nWaterO\n" | nice -n 10 gmx mindist -s "$D/md.tpr" -f "$TRJ" -n "$A/zn_water.ndx" \
    -od "$A/zn_water.xvg" -on "$A/zn_water_n.xvg" -tu ns > "$A/mindist.log" 2>&1

python3 - "$A/zn_water.xvg" <<'PY'
import sys
v = [float(l.split()[1]) * 10 for l in open(sys.argv[1]) if l[0] not in "@#"]
import statistics as st
mean = sum(v) / len(v)
sd = (sum((x - mean) ** 2 for x in v) / len(v)) ** 0.5
frac = 100.0 * sum(1 for x in v if x <= 2.6) / len(v)
print("Zn-最近水氧 n=%d 均值 %.2f SD %.2f 范围 %.2f-%.2f  <=2.6A 占比 %.1f%%"
      % (len(v), mean, sd, min(v), max(v), frac))
PY
