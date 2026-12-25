#!/bin/bash
# PTGS2 平衡（无金属，蛋白+中性配体分立 moleculetype）：nvt 100 ps -> npt 100 ps
# 排队：等 CA4 平衡释放 eq.lock 再起，避免四任务叠压
set -e
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ntmd; unset OMP_NUM_THREADS
W=~/ntmd_runs/A案_MD_batch2
exec 8>$W/val_ca4/eq.lock
flock -w 86400 8 || { echo "等待 CA4 平衡超时"; exit 1; }
cd $W/val_ptgs2
exec 9>eq.lock; flock -n 9 || exit 1
[ -f index.ndx ] || python3 ../make_index.py em.gro index.ndx
SEED=20260901
sed "s/^gen-seed.*/gen-seed          = $SEED/" ../mdp/nvt.mdp > nvt_run.mdp
gmx grompp -f nvt_run.mdp -c em.gro -r em.gro -p topol_md.top -n index.ndx -o nvt.tpr -maxwarn 3 > grompp_nvt.log 2>&1
echo "[$(date +%H:%M)] PTGS2 nvt 启动"
gmx mdrun -deffnm nvt -ntmpi 2 -ntomp 8 -pin off > nvt_run.log 2>&1
echo "[$(date +%H:%M)] PTGS2 nvt 完成"
gmx grompp -f ../mdp/npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol_md.top -n index.ndx -o npt.tpr -maxwarn 3 > grompp_npt.log 2>&1
echo "[$(date +%H:%M)] PTGS2 npt 启动"
gmx mdrun -deffnm npt -ntmpi 2 -ntomp 8 -pin off > npt_run.log 2>&1
echo "[$(date +%H:%M)] PTGS2 npt 完成"
grep -E "^ *[0-9]+ +[0-9.]+$" npt.log | tail -1
