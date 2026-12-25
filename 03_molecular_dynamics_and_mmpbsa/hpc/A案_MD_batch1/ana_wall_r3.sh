#!/bin/bash
# ana_wall_r3.sh —— eto_ca12_wall r3 满 100 ns 全套分析（与 r1/r2、nowall 同口径）
set -o pipefail
source /home/user/miniconda3/etc/profile.d/conda.sh
set +u; conda activate ntmd; set -u
export OMP_NUM_THREADS=2
B=~/ntmd_runs/A案_MD_batch1
D=$B/eto_ca12_wall/r3; A=$D/ana; mkdir -p "$A"; cd "$A" || exit 1

[ -f comb.ndx ] || {
  gmx select -s "$D/md.tpr" -select "backbone" -on bb.ndx > /dev/null 2>&1
  python3 $B/make_lig_ndx.py "$D/npt.gro" MOL lg.ndx
  cat bb.ndx lg.ndx > comb.ndx
}
[ -f whole.xtc ] || printf 'Protein\nSystem\n' | nice -n 10 gmx trjconv -s "$D/md.tpr" \
    -f "$D/md.xtc" -pbc mol -center -o whole.xtc > trj.log 2>&1
[ -f dist5.xvg ] || gmx pairdist -s "$D/md.tpr" -f "$A/whole.xtc" -ref "atomnr 4073" \
    -sel "atomnr 1379" "atomnr 1415" "atomnr 1751" "atomnr 4095" "atomnr 4096" \
    -o dist5.xvg -tu ns > /dev/null 2>&1
[ -f bb2.xvg ] || printf '0\n0\n' | nice -n 10 gmx rms -s "$D/md.tpr" -f whole.xtc -n comb.ndx -o bb2.xvg -tu ns > /dev/null 2>&1
[ -f lig2.xvg ] || printf '0\n1\n' | nice -n 10 gmx rms -s "$D/md.tpr" -f whole.xtc -n comb.ndx -o lig2.xvg -tu ns > /dev/null 2>&1
[ -f prot_lig2.ndx ] || python3 - <<'PY'
with open("prot_lig2.ndx","w") as f:
    f.write("[ Prot ]\n")
    for i in range(1,4073):
        f.write("%5d"%i + ("\n" if i%15==0 or i==4072 else ""))
    f.write("[ LIG ]\n")
    for i in range(4074,4099):
        f.write("%5d"%i + ("\n" if (i-4073)%15==0 or i==4098 else ""))
PY
[ -f pl_mindist.xvg ] || printf 'Prot\nLIG\n' | nice -n 10 gmx mindist -s "$D/md.tpr" -f whole.xtc \
    -n prot_lig2.ndx -od pl_mindist.xvg -tu ns > mindist.log 2>&1
[ -f zn_water.ndx ] || python3 $B/mk_zn_water_ndx.py "$D/npt.gro" zn_water.ndx
[ -f zn_water.xvg ] || printf 'ZN\nWaterO\n' | nice -n 10 gmx mindist -s "$D/md.tpr" -f "$A/whole.xtc" -n zn_water.ndx \
    -od zn_water.xvg -on zn_water_n.xvg -tu ns > zn_water.log 2>&1
[ -f last30.gro ] || printf '0\n' | nice -n 10 gmx trjconv -s "$D/md.tpr" -f "$D/md.xtc" \
    -b 70000 -dt 1000 -o last30.gro > /dev/null 2>&1
echo "=== r3 统计 ==="
python3 $B/eto_stats.py dist5.xvg bb2.xvg lig2.xvg
python3 $B/pocket_multi.py last30.gro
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
