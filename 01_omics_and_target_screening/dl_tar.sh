#!/bin/bash
set -u
RAW="$HOME/haph_nettox/data/raw"
LOG="$HOME/haph_nettox/logs/dl_tar.log"
cd "$RAW" || exit 1
B=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE210nnn/GSE210248/suppl
: > "$LOG"
for f in GSE210248_Human_PA_Integrated.tar.gz GSE210248_Mouse_PA_Integrated.tar.gz; do
  prev=0
  for i in $(seq 1 8); do
    sz=$(stat -c %s "$f" 2>/dev/null || echo 0)
    echo "try $i $f size=$sz" >>"$LOG"
    curl -sL -C - --max-time 1100 -o "$f" "$B/$f" >>"$LOG" 2>&1
    now=$(stat -c %s "$f" 2>/dev/null || echo 0)
    if [ "$now" -gt 0 ] && [ "$now" -eq "$prev" ]; then
      echo "settled $f at $now" >>"$LOG"; break
    fi
    prev=$now
  done
done
echo "TARDONE $(date +%F' '%T)" >>"$LOG"
