#!/bin/bash
# ana_ca4.sh <rep>：Val–CA4 满 100 ns 验收分析（与 batch1 Val 同口径）
# Zn=4021, N1=3989, O1=3987, O2=3988, His NE2/NE2/ND1=1421/1457/1804
set -o pipefail
source /home/user/miniconda3/etc/profile.d/conda.sh
set +u; conda activate ntmd; set -u
export OMP_NUM_THREADS=2
B=~/ntmd_runs/A案_MD_batch1
W=~/ntmd_runs/A案_MD_batch2/val_ca4
rep=$1
D=$W/r$rep; A=$D/ana; mkdir -p "$A"; cd "$A" || exit 1

[ -f comb.ndx ] || {
  gmx select -s "$D/md.tpr" -select "backbone" -on bb.ndx > /dev/null 2>&1
  python3 $B/make_lig_ndx.py "$D/npt.gro" MOL lg.ndx
  cat bb.ndx lg.ndx > comb.ndx
}
[ -f whole.xtc ] || printf 'Protein\nSystem\n' | nice -n 10 gmx trjconv -s "$D/md.tpr" \
    -f "$D/md.xtc" -pbc mol -center -o whole.xtc > trj.log 2>&1
[ -f dist.xvg ] || gmx pairdist -s "$D/md.tpr" -f "$A/whole.xtc" -ref "atomnr 4021" \
    -sel "atomnr 3989" "atomnr 3987" "atomnr 3988" "atomnr 1421" "atomnr 1457" "atomnr 1804" \
    -o dist.xvg -tu ns > /dev/null 2>&1
[ -f bb2.xvg ] || printf '0\n0\n' | nice -n 10 gmx rms -s "$D/md.tpr" -f whole.xtc -n comb.ndx -o bb2.xvg -tu ns > /dev/null 2>&1
[ -f lig2.xvg ] || printf '0\n1\n' | nice -n 10 gmx rms -s "$D/md.tpr" -f whole.xtc -n comb.ndx -o lig2.xvg -tu ns > /dev/null 2>&1
[ -f core.ndx ] || python3 $B/make_core_ca.py "$D/npt.gro" 20 240 core.ndx > /dev/null
[ -f core2.xvg ] || printf '0\n0\n' | nice -n 10 gmx rms -s "$D/md.tpr" -f whole.xtc -n core.ndx -o core2.xvg -tu ns > /dev/null 2>&1
[ -f prot_lig2.ndx ] || python3 - <<'PY'
with open("prot_lig2.ndx","w") as f:
    f.write("[ Prot ]\n")
    for i in range(1,3986):
        f.write("%5d"%i + ("\n" if i%15==0 or i==3985 else ""))
    f.write("[ LIG ]\n")
    for i in range(3986,4021):
        f.write("%5d"%i + ("\n" if (i-3985)%15==0 or i==4020 else ""))
PY
[ -f pl_mindist.xvg ] || printf 'Prot\nLIG\n' | nice -n 10 gmx mindist -s "$D/md.tpr" -f whole.xtc \
    -n prot_lig2.ndx -od pl_mindist.xvg -tu ns > mindist.log 2>&1
[ -f zn_water.ndx ] || python3 $B/mk_zn_water_ndx.py "$D/npt.gro" zn_water.ndx
[ -f zn_water.xvg ] || printf 'ZN\nWaterO\n' | nice -n 10 gmx mindist -s "$D/md.tpr" -f "$A/whole.xtc" -n zn_water.ndx \
    -od zn_water.xvg -on zn_water_n.xvg -tu ns > zn_water.log 2>&1
[ -f last30.gro ] || printf '0\n' | nice -n 10 gmx trjconv -s "$D/md.tpr" -f "$D/md.xtc" \
    -b 70000 -dt 1000 -o last30.gro > /dev/null 2>&1
echo "=== val_ca4 r$rep 统计 ==="
python3 - dist.xvg bb2.xvg lig2.xvg core2.xvg <<'PY'
import sys
def rd(fn):
    xs, ys = [], []
    for l in open(fn):
        if l[0] in "@#": continue
        p = l.split()
        xs.append(float(p[0])); ys.append([float(v) for v in p[1:]])
    return xs, ys
dx, dy = rd(sys.argv[1])
names = ["N1", "O1", "O2", "His1(1421 NE2)", "His2(1457 NE2)", "His3(1804 ND1)"]
print("== Zn 距离（A） n=%d 帧，0-%.1f ns" % (len(dy), dx[-1]))
for i, nm in enumerate(names):
    v = [r[i]*10 for r in dy]
    m = sum(v)/len(v); sd = (sum((x-m)**2 for x in v)/len(v))**0.5
    inwin = 100.0*sum(1 for x in v if 1.8 <= x <= 2.4)/len(v)
    print("  %-16s 均值 %.3f  SD %.3f  范围 %.2f-%.2f  1.8-2.4A占比 %.1f%%" % (nm, m, sd, min(v), max(v), inwin))
bx, by = rd(sys.argv[2]); b = [r[0]*10 for r in by]
n30 = min(range(len(bx)), key=lambda i: abs(bx[i]-30.0)) + 1
m1 = sum(b[:n30])/n30; m2 = sum(b[-n30:])/n30
print("== Cα RMSD（A）均值 %.3f  SD %.3f  首30ns %.3f  末30ns %.3f  漂移 %+.3f" % (sum(b)/len(b), (sum((x-sum(b)/len(b))**2 for x in b)/len(b))**0.5, m1, m2, m2-m1))
lx, ly = rd(sys.argv[3]); lg = [r[0]*10 for r in ly]
m = sum(lg)/len(lg); sd = (sum((x-m)**2 for x in lg)/len(lg))**0.5
print("== 配体重原子 RMSD（A）均值 %.3f  SD %.3f  范围 %.2f-%.2f" % (m, sd, min(lg), max(lg)))
cx, cy = rd(sys.argv[4]); c = [r[0]*10 for r in cy]
n30 = min(range(len(cx)), key=lambda i: abs(cx[i]-30.0)) + 1
m1 = sum(c[:n30])/n30; m2 = sum(c[-n30:])/n30
print("== 核心区 Cα RMSD（A）均值 %.3f  首30ns %.3f  末30ns %.3f  漂移 %+.3f" % (sum(c)/len(c), m1, m2, m2-m1))
PY
python3 $B/pocket_multi.py last30.gro
python3 - pl_mindist.xvg <<'PY'
import sys
v=[float(l.split()[1])*10 for l in open(sys.argv[1]) if l[0] not in "@#"]
m=sum(v)/len(v); sd=(sum((x-m)**2 for x in v)/len(v))**0.5
print("蛋白-配体最近重原子 n=%d 均值 %.2f SD %.2f 最小 %.2f 最大 %.2f  >5A 帧数 %d"%(len(v),m,sd,min(v),max(v),sum(1 for x in v if x>5)))
PY
python3 - zn_water.xvg <<'PY'
import sys
v=[float(l.split()[1])*10 for l in open(sys.argv[1]) if l[0] not in "@#"]
m=sum(v)/len(v); sd=(sum((x-m)**2 for x in v)/len(v))**0.5
print("Zn-最近水氧 n=%d 均值 %.2f SD %.2f 范围 %.2f-%.2f  <=2.6A 占比 %.1f%%"%(len(v),m,sd,min(v),max(v),100.0*sum(1 for x in v if x<=2.6)/len(v)))
PY
echo "=== 完成 ==="
