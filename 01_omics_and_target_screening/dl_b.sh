#!/bin/bash
set -u
RAW="$HOME/haph_nettox/data/raw"
LOG="$HOME/haph_nettox/logs/dl_b.log"
cd "$RAW" || exit 1
: > "$LOG"
B=https://ftp.ncbi.nlm.nih.gov/geo/series

get() {
  u="$1"; f=$(basename "$u"); prev=-1
  for i in $(seq 1 6); do
    if [ -s "$f" ] && gzip -t "$f" 2>/dev/null; then echo "ok $f $(du -h "$f"|cut -f1)" >>"$LOG"; return 0; fi
    sz=$(stat -c %s "$f" 2>/dev/null || echo 0)
    curl -sL -C - --max-time 1100 -o "$f" "$u" >>"$LOG" 2>&1
    now=$(stat -c %s "$f" 2>/dev/null || echo 0)
    if gzip -t "$f" 2>/dev/null; then echo "ok $f $(du -h "$f"|cut -f1)" >>"$LOG"; return 0; fi
    if [ "$now" -eq "$sz" ]; then echo "stall $f at $now" >>"$LOG"; sleep 3; fi
  done
  echo "FAIL $f" >>"$LOG"; return 1
}

get "$B/GSE117nnn/GSE117261/matrix/GSE117261_series_matrix.txt.gz"
get "$B/GSE8nnn/GSE8078/matrix/GSE8078_series_matrix.txt.gz"
get "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL1nnn/GPL1355/annot/GPL1355.annot.gz"
echo "BDONE $(date +%F' '%T)" >>"$LOG"
