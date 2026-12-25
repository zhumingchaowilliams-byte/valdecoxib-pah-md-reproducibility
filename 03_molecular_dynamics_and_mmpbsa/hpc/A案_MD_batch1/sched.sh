#!/bin/bash
# sched.sh <队列文件> —— 每条一行 "体系 重复号 seed"，双任务各 56 线程分插槽并行
# flock 单实例锁：防止重复提交导致双份跑同一队列
cd "$(dirname "$0")" || exit 1
exec 9>/tmp/ntmd_sched.lock
flock -n 9 || { echo "已有调度在跑，退出"; exit 1; }
mkdir -p logs
n=0; p1=""
while read -r sys rep seed; do
  [ -z "$sys" ] && continue
  tag="${sys}_r${rep}"
  if [ $((n % 2)) -eq 0 ]; then
    bash run_rep.sh "$sys" "$rep" "$seed" 0-27,56-83 > "logs/$tag.log" 2>&1 &
    p1=$!
  else
    bash run_rep.sh "$sys" "$rep" "$seed" 28-55,84-111 > "logs/$tag.log" 2>&1 &
    p2=$!
    wait $p1 $p2
  fi
  n=$((n + 1))
done < "$1"
if [ $((n % 2)) -eq 1 ]; then wait $p1; fi
echo "队列全部结束 $(date +%F_%T)"
