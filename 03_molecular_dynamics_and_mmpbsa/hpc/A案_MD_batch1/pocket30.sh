#!/bin/bash
# pocket30.sh <体系> <重复>...：末 30 ns 每 1 ns 一帧的口袋占据均值
source /home/user/miniconda3/etc/profile.d/conda.sh; set +u; conda activate ntmd; set -u
export OMP_NUM_THREADS=2
cd ~/ntmd_runs/A案_MD_batch1 || exit 1
sys=$1; shift
for r in "$@"; do
  D=$sys/r$r; A=$D/ana
  [ -f "$A/last30.gro" ] || printf '0\n' | nice -n 10 gmx trjconv -s "$D/md.tpr" -f "$D/md.xtc" \
      -b 70000 -dt 1000 -o "$A/last30.gro" > /dev/null 2>&1
  echo "-- $sys r$r 末 30 ns"
  python3 pocket_multi.py "$A/last30.gro"
done
