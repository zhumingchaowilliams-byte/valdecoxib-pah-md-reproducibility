#!/bin/bash
cd ~/ntmd_runs/A案_MD_batch1/bench || exit 1
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ntmd
echo "### B' 双任务各 56 线程，taskset 分插槽，-pin off"
taskset -c 0-27,56-83 gmx mdrun -s b50.tpr -deffnm c1 -ntmpi 4 -ntomp 14 -pin off >/dev/null 2>&1 &
p1=$!
taskset -c 28-55,84-111 gmx mdrun -s b50.tpr -deffnm c2 -ntmpi 4 -ntomp 14 -pin off >/dev/null 2>&1 &
p2=$!
wait $p1 $p2
echo -n "  c1 "; grep -E "^Performance:" c1.log | tail -1
echo -n "  c2 "; grep -E "^Performance:" c2.log | tail -1
