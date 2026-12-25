#!/bin/bash
# CA4 平衡：nvt 100 ps -> npt 100 ps（16 线程，让位于两条 100 ns 生产）
set -e
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ntmd; unset OMP_NUM_THREADS
cd ~/ntmd_runs/A案_MD_batch2/val_ca4
exec 9>eq.lock; flock -n 9 || { echo "已有平衡进程在跑"; exit 1; }
[ -f index.ndx ] || python3 ../make_index.py em.gro index.ndx
SEED=20260901
sed "s/^gen-seed.*/gen-seed          = $SEED/" ../mdp/nvt.mdp > nvt_run.mdp
gmx grompp -f nvt_run.mdp -c em.gro -r em.gro -p topol_md.top -n index.ndx -o nvt.tpr -maxwarn 3 > grompp_nvt.log 2>&1
echo "[$(date +%H:%M)] nvt 启动"
gmx mdrun -deffnm nvt -ntmpi 2 -ntomp 8 -pin off > nvt_run.log 2>&1
echo "[$(date +%H:%M)] nvt 完成"
gmx grompp -f ../mdp/npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol_md.top -n index.ndx -o npt.tpr -maxwarn 3 > grompp_npt.log 2>&1
echo "[$(date +%H:%M)] npt 启动"
gmx mdrun -deffnm npt -ntmpi 2 -ntomp 8 -pin off > npt_run.log 2>&1
echo "[$(date +%H:%M)] npt 完成"
grep -E "^ *[0-9]+ +[0-9.]+$" npt.log | tail -1
