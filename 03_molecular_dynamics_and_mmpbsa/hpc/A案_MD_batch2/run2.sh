#!/bin/bash
# run2.sh —— 单槽位顺序推进：PTGS2 平衡（nvt+npt，56 线程）→ CA4 r1/r2/r3 生产
set +u
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ntmd; unset OMP_NUM_THREADS
B=~/ntmd_runs/A案_MD_batch1
W=~/ntmd_runs/A案_MD_batch2
CPU=28-55,84-111

# 1) PTGS2 平衡
cd $W/val_ptgs2
cp -n prot/posre.itp . 2>/dev/null
sed "s/^gen-seed.*/gen-seed          = 20260901/" ../mdp/nvt.mdp > nvt_run.mdp
taskset -c $CPU gmx grompp -f nvt_run.mdp -c em.gro -r em.gro -p topol_md.top -n index.ndx -o nvt.tpr -maxwarn 3 > grompp_nvt.log 2>&1
echo "[$(date +%m-%d_%H:%M)] PTGS2 nvt 启动"
taskset -c $CPU gmx mdrun -deffnm nvt -ntmpi 4 -ntomp 14 -pin off > nvt_run.log 2>&1
echo "[$(date +%m-%d_%H:%M)] PTGS2 nvt 完成"
taskset -c $CPU gmx grompp -f ../mdp/npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol_md.top -n index.ndx -o npt.tpr -maxwarn 3 > grompp_npt.log 2>&1
echo "[$(date +%m-%d_%H:%M)] PTGS2 npt 启动"
taskset -c $CPU gmx mdrun -deffnm npt -ntmpi 4 -ntomp 14 -pin off > npt_run.log 2>&1
echo "[$(date +%m-%d_%H:%M)] PTGS2 npt 完成 $(grep -E '^ *[0-9]+ +[0-9.]+$' npt.log | tail -1)"

# 2) CA4 生产（每条自带 nvt/npt/100ns）
for rep in 1 2 3; do
  rm -rf $W/val_ca4/r$rep
  echo "[$(date +%m-%d_%H:%M)] val_ca4 r$rep 启动"
  cd $W
  bash $B/run_rep.sh val_ca4 $rep 2026090$rep $CPU > $W/logs_ca4_r$rep.log 2>&1
  echo "[$(date +%m-%d_%H:%M)] val_ca4 r$rep 结束"
done
echo "[$(date +%m-%d_%H:%M)] 队列完成"
