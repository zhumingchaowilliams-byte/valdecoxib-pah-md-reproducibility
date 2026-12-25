#!/bin/bash
# ana_ptgs2.sh <rep>：Val–PTGS2 满 100 ns 验收分析（与 CA4 / wall 同口径）
# 蛋白 1..8831，配体 MOL 8832..8867（36 原子，重原子 22）
set -o pipefail
source /home/user/miniconda3/etc/profile.d/conda.sh
set +u; conda activate ntmd; set -u
export OMP_NUM_THREADS=2
B=~/ntmd_runs/A案_MD_batch1
W=~/ntmd_runs/A案_MD_batch2/val_ptgs2
rep=$1
D=$W/r$rep; A=$D/ana; mkdir -p "$A"; cd "$A" || exit 1

[ -f comb.ndx ] || {
  gmx select -s "$D/md.tpr" -select "backbone" -on bb.ndx > /dev/null 2>&1
  python3 $B/make_lig_ndx.py "$D/npt.gro" MOL lg.ndx
  cat bb.ndx lg.ndx > comb.ndx
}
[ -f whole.xtc ] || printf 'Protein\nSystem\n' | nice -n 10 gmx trjconv -s "$D/md.tpr" \
    -f "$D/md.xtc" -pbc mol -center -o whole.xtc > trj.log 2>&1
[ -f bb2.xvg ] || printf '0\n0\n' | nice -n 10 gmx rms -s "$D/md.tpr" -f whole.xtc -n comb.ndx -o bb2.xvg -tu ns > /dev/null 2>&1
[ -f lig2.xvg ] || printf '0\n1\n' | nice -n 10 gmx rms -s "$D/md.tpr" -f whole.xtc -n comb.ndx -o lig2.xvg -tu ns > /dev/null 2>&1
[ -f prot_lig2.ndx ] || python3 - <<'PY'
with open("prot_lig2.ndx","w") as f:
    f.write("[ Prot ]\n")
    for i in range(1,8832):
        f.write("%5d"%i + ("\n" if i%15==0 or i==8831 else ""))
    f.write("[ LIG ]\n")
    for i in range(8832,8868):
        f.write("%5d"%i + ("\n" if (i-8831)%15==0 or i==8867 else ""))
PY
[ -f pl_mindist.xvg ] || printf 'Prot\nLIG\n' | nice -n 10 gmx mindist -s "$D/md.tpr" -f whole.xtc \
    -n prot_lig2.ndx -od pl_mindist.xvg -tu ns > mindist.log 2>&1
[ -f last30.gro ] || printf '0\n' | nice -n 10 gmx trjconv -s "$D/md.tpr" -f "$D/md.xtc" \
    -b 70000 -dt 1000 -o last30.gro > /dev/null 2>&1
echo "=== val_ptgs2 r$rep 统计 ==="
python3 - bb2.xvg lig2.xvg <<'PY'
import sys
def rd(fn):
    xs, ys = [], []
    for l in open(fn):
        if l[0] in "@#": continue
        p = l.split()
        xs.append(float(p[0])); ys.append([float(v) for v in p[1:]])
    return xs, ys
bx, by = rd(sys.argv[1]); b = [r[0]*10 for r in by]
n30 = min(range(len(bx)), key=lambda i: abs(bx[i]-30.0)) + 1
m1 = sum(b[:n30])/n30; m2 = sum(b[-n30:])/n30
print("== Cα RMSD（A）均值 %.3f  SD %.3f  首30ns %.3f  末30ns %.3f  漂移 %+.3f" % (sum(b)/len(b), (sum((x-sum(b)/len(b))**2 for x in b)/len(b))**0.5, m1, m2, m2-m1))
lx, ly = rd(sys.argv[2]); lg = [r[0]*10 for r in ly]
m = sum(lg)/len(lg); sd = (sum((x-m)**2 for x in lg)/len(lg))**0.5
print("== 配体重原子 RMSD（A）均值 %.3f  SD %.3f  范围 %.2f-%.2f" % (m, sd, min(lg), max(lg)))
PY
python3 $B/pocket_multi.py last30.gro
python3 - pl_mindist.xvg <<'PY'
import sys
v=[float(l.split()[1])*10 for l in open(sys.argv[1]) if l[0] not in "@#"]
m=sum(v)/len(v); sd=(sum((x-m)**2 for x in v)/len(v))**0.5
print("蛋白-配体最近原子 n=%d 均值 %.2f SD %.2f 最小 %.2f 最大 %.2f  >5A 帧数 %d"%(len(v),m,sd,min(v),max(v),sum(1 for x in v if x>5)))
PY
echo "=== 完成 ==="
