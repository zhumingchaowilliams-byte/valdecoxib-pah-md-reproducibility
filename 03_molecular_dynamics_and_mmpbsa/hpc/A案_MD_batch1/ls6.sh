#!/bin/bash
cd ~/ntmd_runs/A案_MD_batch1 || exit 1
source ~/miniconda3/etc/profile.d/conda.sh
conda activate ntmd
bash sched.sh queue_val6.txt
