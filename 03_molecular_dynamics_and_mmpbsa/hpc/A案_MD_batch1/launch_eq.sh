#!/bin/bash
cd ~/ntmd_runs/A案_MD_batch1 || exit 1
source ~/miniconda3/etc/profile.d/conda.sh
conda activate ntmd
bash run_eq.sh val_ca12 56 101 > /tmp/eq_val.log 2>&1 &
p1=$!
bash run_eq.sh eto_ca12 56 102 > /tmp/eq_eto.log 2>&1 &
p2=$!
wait $p1 $p2
echo "两套体系平衡结束"
