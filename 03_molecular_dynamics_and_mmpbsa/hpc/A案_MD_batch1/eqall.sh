#!/bin/bash
cd ~/ntmd_runs/A案_MD_batch1 || exit 1
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ntmd
# val_ca2 先用修好的拓扑重新最小化
cd val_ca2
gmx grompp -f ../mdp/em.mdp -c em_start.gro -p topol_md.top -o em.tpr -maxwarn 3 >/dev/null 2>&1
gmx mdrun -deffnm em -ntmpi 8 -ntomp 14 -pin on >/dev/null 2>&1
cd ..
echo "val_ca2 em 完成"

bash run_eq.sh val_ca12 101 0-27,56-83 &
p1=$!
bash run_eq.sh eto_ca12 102 28-55,84-111 &
p2=$!
wait $p1 $p2
bash run_eq.sh val_ca2 103 0-27,56-83
echo "三套体系平衡全部结束"
