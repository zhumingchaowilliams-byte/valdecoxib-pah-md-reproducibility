#!/bin/bash
# val_ca2_fix.sh：val_ca2 的配体组原本含 Zn（23 原子），改为 22 个有机重原子后重算配体 RMSD
source /home/user/miniconda3/etc/profile.d/conda.sh; set +u; conda activate ntmd; set -u
export OMP_NUM_THREADS=2
cd ~/ntmd_runs/A案_MD_batch1 || exit 1
for r in "$@"; do
  D=val_ca2/r$r; A=$D/ana
  rm -f "$A/lg.ndx" "$A/comb.ndx" "$A/lig3.xvg"
  python3 make_lig_ndx.py "$D/npt.gro" COX "$A/lg.ndx"
  gmx select -s "$D/md.tpr" -select "backbone" -on "$A/bb.ndx" > /dev/null 2>&1
  cat "$A/bb.ndx" "$A/lg.ndx" > "$A/comb.ndx"
  printf '0\n1\n' | nice -n 10 gmx rms -s "$D/md.tpr" -f "$A/whole.xtc" -n "$A/comb.ndx" \
      -o "$A/lig3.xvg" -tu ns > /dev/null 2>&1
  python3 - "$A/lig3.xvg" "$A/lig2.xvg" "$r" <<'PY'
import sys
def rd(f):
    return [float(l.split()[1])*10 for l in open(f) if l[0] not in '@#']
a = rd(sys.argv[1]); b = rd(sys.argv[2])
def ms(v):
    m=sum(v)/len(v); return m,(sum((x-m)**2 for x in v)/len(v))**0.5
ma,sa=ms(a); mb,sb=ms(b)
print("r%s 含 Zn 23 原子 %.3f±%.3f | 仅有机 22 原子 %.3f±%.3f | 差 %+.3f"
      % (sys.argv[3], mb, sb, ma, sa, ma-mb))
PY
done
