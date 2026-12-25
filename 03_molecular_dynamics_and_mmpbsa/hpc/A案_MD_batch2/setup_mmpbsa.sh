#!/bin/bash
# setup_mmpbsa.sh <rep> [endframe]
# 准备 Val–PTGS2 r<rep> 的 MM-PBSA 目录：索引、50–100 ns 每 1 ns 一帧的轨迹、输入文件
set -o pipefail
source /home/user/miniconda3/etc/profile.d/conda.sh
set +u; conda activate ntmd; set -u
export OMP_NUM_THREADS=1
B=/home/user/ntmd_runs/A案_MD_batch1
W=/home/user/ntmd_runs/A案_MD_batch2/val_ptgs2
rep=$1
echo "REP=$rep END=${2:-51}"
end=${2:-51}
D=$W/r$rep; M=/home/user/ntmd_runs/A案_MD_batch2/mmpbsa/ptgs2_r$rep
mkdir -p "$M"; cd "$M" || exit 1

[ -f rec_lig.ndx ] || python3 - <<'PY'
with open("rec_lig.ndx","w") as f:
    f.write("[ Receptor ]\n")
    for i in range(1,8832):
        f.write("%5d"%i + ("\n" if i%15==0 or i==8831 else ""))
    f.write("[ Ligand ]\n")
    for i in range(8832,8868):
        f.write("%5d"%i + ("\n" if (i-8831)%15==0 or i==8867 else ""))
PY

[ -f traj_50_100.xtc ] || printf '0\n' | gmx trjconv -s "$D/md.tpr" -f "$D/ana/whole.xtc" \
    -b 50000 -e 100000 -dt 1000 -o traj_50_100.xtc > trj.log 2>&1

cat > mmpbsa.in <<EOF
&general
  sys_name="Val_PTGS2_r${rep}",
  startframe=1, endframe=${end}, interval=1,
  temperature=310.0,
  verbose=1,
/
&gb
  igb=5, saltcon=0.150,
/
&pb
  istrng=0.150, fillratio=4.0,
/
EOF
echo "== setup done =="
ls -la traj_50_100.xtc rec_lig.ndx mmpbsa.in
