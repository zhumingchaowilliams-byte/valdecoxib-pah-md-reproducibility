#!/bin/bash
set -u
RAW="$HOME/haph_nettox/data/raw"
LOG="$HOME/haph_nettox/logs/dl_a.log"
DONE="$HOME/haph_nettox/logs/dl_a.done"
mkdir -p "$RAW" "$(dirname "$LOG")"
cd "$RAW" || exit 1
rm -f "$DONE"
B=https://ftp.ncbi.nlm.nih.gov/geo/series

fetch() {
  u="$1"; f=$(basename "$u")
  if [ -s "$f" ] && gzip -t "$f" 2>/dev/null; then
    echo "skip $f $(du -h "$f" | cut -f1)" >>"$LOG"; return 0
  fi
  if curl -sL --retry 4 --retry-delay 3 --max-time 1200 -C - -o "$f" "$u"; then
    if gzip -t "$f" 2>/dev/null; then
      echo "ok $f $(du -h "$f" | cut -f1)" >>"$LOG"; return 0
    fi
    echo "BAD_GZIP $f" >>"$LOG"; return 1
  fi
  echo "FAIL $f" >>"$LOG"; return 1
}

echo "start $(date +%F' '%T)" >>"$LOG"
fetch "$B/GSE256nnn/GSE256539/matrix/GSE256539_series_matrix.txt.gz"
fetch "$B/GSE159nnn/GSE159668/matrix/GSE159668_series_matrix.txt.gz"
fetch "$B/GSE1nnn/GSE1909/matrix/GSE1909_series_matrix.txt.gz"
fetch "$B/GSE159nnn/GSE159668/suppl/GSE159668_mRNA.txt.gz"
fetch "$B/GSE210nnn/GSE210248/suppl/GSE210248_Human_PA_Metadata.csv.gz"
fetch "$B/GSE210nnn/GSE210248/suppl/GSE210248_Murine_PA_Metadata.csv.gz"
fetch "$B/GSE210nnn/GSE210248/suppl/GSE210248_Human_PA_Integrated.tar.gz"
fetch "$B/GSE210nnn/GSE210248/suppl/GSE210248_Mouse_PA_Integrated.tar.gz"
echo "end $(date +%F' '%T)" >>"$LOG"
touch "$DONE"
