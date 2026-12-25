#!/bin/bash
# 等 r3 的 mdrun 退出后，占用其插槽跑 val_ptgs2 r1-r3
set +u
B=~/ntmd_runs/A案_MD_batch1
W=~/ntmd_runs/A案_MD_batch2
TGT=$B/eto_ca12_wall/r3
echo "[$(date +%m-%d_%H:%M)] 等待 wall r3 退出"
while :; do
  hit=0
  for p in $(ls /proc | grep -E '^[0-9]+$'); do
    cwd=$(readlink /proc/$p/cwd 2>/dev/null) || continue
    [ "$cwd" = "$TGT" ] || continue
    tr '\0' ' ' < /proc/$p/cmdline 2>/dev/null | grep -q "deffnm md" && hit=1 && break
  done
  [ $hit -eq 0 ] && break
  sleep 300
done
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ntmd; unset OMP_NUM_THREADS
echo "[$(date +%m-%d_%H:%M)] r3 结束，启动 val_ptgs2 r1"
for rep in 1 2 3; do
  rm -rf $W/val_ptgs2/r$rep
  cd $W
  bash $B/run_rep.sh val_ptgs2 $rep 2026090$rep 0-27,56-83 > $W/logs_ptgs2_r$rep.log 2>&1
  echo "[$(date +%m-%d_%H:%M)] val_ptgs2 r$rep 结束"
done
echo "[$(date +%m-%d_%H:%M)] 队列完成"
