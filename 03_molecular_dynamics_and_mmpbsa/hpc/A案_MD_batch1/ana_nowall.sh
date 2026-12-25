#!/bin/bash
# ana_nowall.sh —— 无壁 20 ns 对照全套分析（与壁体系同口径）
set -o pipefail
source /home/user/miniconda3/etc/profile.d/conda.sh
set +u; conda activate ntmd; set -u
export OMP_NUM_THREADS=2
B=~/ntmd_runs/A案_MD_batch1
cd $B || exit 1
D=$B/eto_ca12_nowall/r1; A=$D/ana; mkdir -p "$A"; cd "$A" || exit 1

[ -f comb.ndx ] || {
  gmx select -s "$D/md.tpr" -select "backbone" -on bb.ndx > /dev/null 2>&1
  python3 $B/make_lig_ndx.py "$D/npt.gro" MOL lg.ndx
  cat bb.ndx lg.ndx > comb.ndx
}
# PBC 修正轨迹
[ -f whole.xtc ] || printf 'Protein\nSystem\n' | nice -n 10 gmx trjconv -s "$D/md.tpr" \
    -f "$D/md.xtc" -pbc mol -center -o whole.xtc > trj.log 2>&1
# Zn 距离（His NE2/NE2/ND1、O1、O2）
[ -f dist5.xvg ] || gmx pairdist -s "$D/md.tpr" -f "$A/whole.xtc" -ref "atomnr 4073" \
    -sel "atomnr 1379" "atomnr 1415" "atomnr 1751" "atomnr 4095" "atomnr 4096" \
    -o dist5.xvg -tu ns > /dev/null 2>&1
# 蛋白与配体 RMSD
[ -f bb2.xvg ] || printf '0\n0\n' | nice -n 10 gmx rms -s "$D/md.tpr" -f whole.xtc -n comb.ndx -o bb2.xvg -tu ns > /dev/null 2>&1
[ -f lig2.xvg ] || printf '0\n1\n' | nice -n 10 gmx rms -s "$D/md.tpr" -f whole.xtc -n comb.ndx -o lig2.xvg -tu ns > /dev/null 2>&1
# 蛋白-配体最近重原子
[ -f prot_lig.ndx ] || python3 $B/make_lig_ndx.py "$D/npt.gro" MOL prot_lig.ndx
[ -f pl_mindist.xvg ] || printf 'Prot\nLIG\n' | nice -n 10 gmx mindist -s "$D/md.tpr" -f whole.xtc \
    -n prot_lig.ndx -od pl_mindist.xvg -tu ns > mindist.log 2>&1
# Zn-最近水氧
[ -f zn_water.ndx ] || python3 $B/mk_zn_water_ndx.py "$D/npt.gro" zn_water.ndx
printf 'ZN\nWaterO\n' | nice -n 10 gmx mindist -s "$D/md.tpr" -f "$A/whole.xtc" -n zn_water.ndx \
    -od zn_water.xvg -on zn_water_n.xvg -tu ns > zn_water.log 2>&1
# 末 10 ns 口袋（每 1 ns 一帧）
[ -f last10.gro ] || printf '0\n' | nice -n 10 gmx trjconv -s "$D/md.tpr" -f "$D/md.xtc" \
    -b 10000 -dt 1000 -o last10.gro > /dev/null 2>&1
echo "=== 统计 ==="
python3 $B/eto_stats.py dist5.xvg bb2.xvg lig2.xvg
python3 $B/pocket_multi.py last10.gro
python3 - pl_mindist.xvg <<'PY'
import sys
v=[float(l.split()[1])*10 for l in open(sys.argv[1]) if l[0] not in "@#"]
m=sum(v)/len(v); sd=(sum((x-m)**2 for x in v)/len(v))**0.5
print("蛋白-配体最近重原子 n=%d 均值 %.2f SD %.2f 最大 %.2f  >5A 帧数 %d"%(len(v),m,sd,max(v),sum(1 for x in v if x>5)))
PY
python3 - zn_water.xvg <<'PY'
import sys
v=[float(l.split()[1])*10 for l in open(sys.argv[1]) if l[0] not in "@#"]
m=sum(v)/len(v); sd=(sum((x-m)**2 for x in v)/len(v))**0.5
print("Zn-最近水氧 n=%d 均值 %.2f SD %.2f 范围 %.2f-%.2f  <=2.6A 占比 %.1f%%"%(len(v),m,sd,min(v),max(v),100.0*sum(1 for x in v if x<=2.6)/len(v)))
PY
echo "=== 完成 ==="
