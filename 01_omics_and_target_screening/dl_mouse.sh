#!/bin/bash
cd ~/haph_nettox/data/raw || exit 1
U=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE210nnn/GSE210248/suppl/GSE210248_Mouse_PA_Integrated.tar.gz
F=GSE210248_Mouse_PA_Integrated.tar.gz
for i in $(seq 1 40); do
  curl -sL -C - --max-time 1000 -o "$F" "$U"
  if gzip -t "$F" 2>/dev/null; then echo "MOUSEOK $(stat -c%s "$F")"; exit 0; fi
  s1=$(stat -c%s "$F"); sleep 5; s2=$(stat -c%s "$F")
  echo "try$i size=$s2"
  if [ "$s1" = "$s2" ] && [ "$i" -gt 3 ]; then echo "STALLED"; exit 1; fi
done
echo "GAVEUP"
