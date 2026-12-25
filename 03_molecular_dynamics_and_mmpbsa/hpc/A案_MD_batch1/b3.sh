#!/bin/bash
cd ~/ntmd_runs/A案_MD_batch1/bench || exit 1
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ntmd
for cfg in "7 8" "14 4" "2 28"; do
  set -- $cfg; npi=$1; nomp=$2
  rm -f d1.* d2.*
  echo "### 双任务 56 线程，${npi}x${nomp}"
  taskset -c 0-27,56-83 gmx mdrun -s b50.tpr -deffnm d1 -ntmpi $npi -ntomp $nomp -pin off >/dev/null 2>&1 &
  p1=$!
  taskset -c 28-55,84-111 gmx mdrun -s b50.tpr -deffnm d2 -ntmpi $npi -ntomp $nomp -pin off >/dev/null 2>&1 &
  p2=$!
  wait $p1 $p2
  echo -n "  d1 "; grep -E "^Performance:" d1.log | tail -1
  echo -n "  d2 "; grep -E "^Performance:" d2.log | tail -1
done
