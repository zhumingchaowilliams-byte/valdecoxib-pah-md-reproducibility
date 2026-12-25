#!/bin/bash
# analyze.sh —— 10 ns 试点的配位分析（与主运行解耦，可反复重跑）
set +u
export GMX_MAXBACKUP=-1
GMX=/home/user/miniconda3/envs/ntmd/bin/gmx
PY=/home/user/miniconda3/envs/ntmd/bin/python
cd "$(dirname "$0")" || exit 1

$GMX pairdist -s md.tpr -f md.xtc -n index.ndx \
    -ref 'group "ZN"' -sel 'group "CORD"' \
    -refgrouping none -selgrouping none -o cord.xvg -cutoff 6.0 \
    > logs/14_pairdist.log 2>&1
echo "=== Zn 到 CORD 组四条距离 ==="
$PY analyze_cord.py cord.xvg index.ndx

echo
echo "=== Zn 到蛋白最近原子距离（判断锌是否离开蛋白） ==="
$GMX pairdist -s md.tpr -f md.xtc -n index.ndx \
    -ref 'group "ZN"' -sel 'group "Protein"' -o zn_prot_min.xvg \
    > logs/16_zn_prot.log 2>&1
$PY - <<'EOF'
import statistics as st
v = []
for line in open("zn_prot_min.xvg"):
    s = line.strip()
    if not s or s[0] in "#@":
        continue
    f = s.split()
    v.append((float(f[0]), float(f[1]) * 10.0))
if v:
    d = [x[1] for x in v]
    print("帧数 %d，Zn–蛋白最近距离 均值 %.2f Å，最小 %.2f，最大 %.2f"
          % (len(d), st.mean(d), min(d), max(d)))
EOF
