#!/bin/bash
# run_ptgs2_mmpbsa.sh —— Val–PTGS2 r1–r3 全段 50–100 ns 每 1 ns 一帧（51 帧）GB+PB
set +u
source /home/user/miniconda3/etc/profile.d/conda.sh
conda activate ntmd
set -u
export OMP_NUM_THREADS=1
B=/home/user/ntmd_runs/A案_MD_batch2
D=$B/val_ptgs2
NT=40
LOG=$B/mmpbsa/run_all.log
for rep in 1 2 3; do
  M=$B/mmpbsa/ptgs2_r$rep
  mkdir -p "$M"; cd "$M" || exit 1
  if [ ! -f mmpbsa.ndx ]; then
    printf 'q\n' | gmx make_ndx -f "$D/r$rep/md.tpr" -o base.ndx > mk.log 2>&1
    python3 - <<'PY'
txt=open('base.ndx').read()
f=open('mmpbsa.ndx','w')
f.write(txt.rstrip('\n')+'\n[ Receptor ]\n')
for i in range(1,8832):
    f.write('%5d'%i + ('\n' if i%15==0 or i==8831 else ''))
f.write('[ Ligand ]\n')
for i in range(8832,8868):
    f.write('%5d'%i + ('\n' if (i-8831)%15==0 or i==8867 else ''))
f.close()
PY
  fi
  if [ ! -f traj_0_100.xtc ]; then
    printf '0\n' | gmx trjconv -s "$D/r$rep/md.tpr" -f "$D/r$rep/ana/whole.xtc" \
      -b 0 -e 100000 -dt 1000 -o traj_0_100.xtc > trj.log 2>&1
  fi
  cat > mmpbsa.in <<EOF
&general
  sys_name="Val_PTGS2_r$rep",
  startframe=51, endframe=101, interval=1,
  temperature=310.0, verbose=1,
/
&gb
  igb=5, saltcon=0.150,
/
&pb
  istrng=0.150, fillratio=4.0,
/
EOF
  rm -f _GMXMMPBSA_* FINAL_RESULTS.dat FINAL_RESULTS.csv run.log
  echo "== start rep $rep $(date '+%F %T') ==" >> "$LOG"
  mpirun --bind-to none -np $NT gmx_MMPBSA MPI -O -i mmpbsa.in -cs "$D/r$rep/md.tpr" \
    -ci mmpbsa.ndx -cg 21 22 -ct traj_0_100.xtc -cp "$D/topol_md.top" \
    -o FINAL_RESULTS.dat -eo FINAL_RESULTS.csv -nogui > run.log 2>&1
  echo "== rep $rep exit=$? $(date '+%F %T') ==" >> "$LOG"
done
echo ALLDONE >> "$LOG"
