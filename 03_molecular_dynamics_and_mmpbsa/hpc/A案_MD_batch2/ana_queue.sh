#!/bin/bash
source /home/user/miniconda3/etc/profile.d/conda.sh
set +u; conda activate ntmd; set -u
B=/home/user/ntmd_runs/A案_MD_batch1
bash $B/ana_ca4.sh 2 > $B/ana_ca4_r2.log 2>&1
bash $B/ana_ca4.sh 3 > $B/ana_ca4_r3.log 2>&1
bash $B/ana_ptgs2.sh 1 > $B/ana_ptgs2_r1.log 2>&1
bash $B/ana_ptgs2.sh 2 > $B/ana_ptgs2_r2.log 2>&1
echo DONE > $B/ana_batch2.done
