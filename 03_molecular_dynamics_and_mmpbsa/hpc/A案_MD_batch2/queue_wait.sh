#!/bin/bash
# queue_wait.sh —— 等 nowall r1 的 mdrun 退出后，占用其插槽跑 CA4 r1
set -u
B=~/ntmd_runs/A案_MD_batch1
W=~/ntmd_runs/A案_MD_batch2
TGT=$B/eto_ca12_nowall/r1
echo "[$(date +%H:%M)] 等待 $TGT 的 mdrun 退出"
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
echo "[$(date +%H:%M)] nowall 已结束，启动 val_ca4 r1"
cd $W
bash $B/run_rep.sh val_ca4 1 20260901 28-55,84-111 > $W/logs_ca4_r1.log 2>&1
echo "[$(date +%H:%M)] val_ca4 r1 结束"
