#!/bin/bash
# run_rep.sh <体系目录> <重复号> <seed> <cpus>
# 单条重复：nvt 100 ps → npt 100 ps → 生产；全部在 <体系>/r<N>/ 内
# 若 r<N>/.RESUME 存在且有 md.cpt，则走续跑分支（接 md200.mdp 续到 200 ns）
set -e
sys=$1; rep=$2; seed=$3; cpus=${4:-0-27,56-83}
GMX=${GMX:-gmx}
cd "$sys"

# ---------- 续跑分支 ----------
if [ -f "r$rep/.RESUME" ] && [ -f "r$rep/md.cpt" ]; then
  echo "== $sys r$rep 续跑 =="
  cd "r$rep"
  [ -f md_100ns.tpr ] || cp md.tpr md_100ns.tpr
  [ -f md.log ] && [ ! -f md_100ns.log ] && cp md.log md_100ns.log
  [ -f md.edr ] && [ ! -f md_100ns.edr ] && cp md.edr md_100ns.edr
  taskset -c $cpus $GMX grompp -f ../../mdp/md200.mdp -c npt.gro -t md.cpt \
      -p ../topol_md.top -n ../index.ndx -o md200.tpr -maxwarn 3 >/dev/null 2>&1
  taskset -c $cpus $GMX mdrun -s md200.tpr -deffnm md -ntmpi 4 -ntomp 14 -pin off -cpi md.cpt >/dev/null 2>&1
  echo "== ${sys} r${rep} 续跑完成 $(date +%F_%T) =="
  exit 0
fi

[ -f index.ndx ] || python ../make_index.py em.gro index.ndx
mkdir -p r$rep && cd r$rep

sed "s/^gen-seed.*/gen-seed          = $seed/" ../../mdp/nvt.mdp > nvt.mdp

taskset -c $cpus $GMX grompp -f nvt.mdp -c ../em.gro -r ../em.gro -p ../topol_md.top -n ../index.ndx -o nvt.tpr -maxwarn 3 >/dev/null 2>&1
taskset -c $cpus $GMX mdrun -deffnm nvt -ntmpi 4 -ntomp 14 -pin off >/dev/null 2>&1
taskset -c $cpus $GMX grompp -f ../../mdp/npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p ../topol_md.top -n ../index.ndx -o npt.tpr -maxwarn 3 >/dev/null 2>&1
taskset -c $cpus $GMX mdrun -deffnm npt -ntmpi 4 -ntomp 14 -pin off >/dev/null 2>&1
MDP_MD=../../mdp/md.mdp
if [ -f ../.NS20 ]; then MDP_MD=../../mdp/md20.mdp; fi
taskset -c $cpus $GMX grompp -f $MDP_MD -c npt.gro -t npt.cpt -p ../topol_md.top -n ../index.ndx -o md.tpr -maxwarn 3 >/dev/null 2>&1
taskset -c $cpus $GMX mdrun -deffnm md -ntmpi 4 -ntomp 14 -pin off -cpi md.cpt >/dev/null 2>&1
echo "== ${sys} r${rep} 完成 $(date +%F_%T) =="
