#!/bin/bash
# run_eq.sh <体系目录> <seed> <cpus>  —— nvt 100 ps → npt 100 ps（taskset 限定插槽）
set -e
d=$1; seed=${2:-20260901}; cpus=${3:-0-27,56-83}
GMX=${GMX:-gmx}; MDP=${MDP:-mdp}
cd "$d"
[ -f index.ndx ] || python ../make_index.py em.gro index.ndx
sed "s/^gen-seed.*/gen-seed          = $seed/" ../$MDP/nvt.mdp > nvt_run.mdp

taskset -c $cpus $GMX grompp -f nvt_run.mdp -c em.gro -r em.gro -p topol_md.top -n index.ndx -o nvt.tpr -maxwarn 3 >/dev/null 2>&1
taskset -c $cpus $GMX mdrun -deffnm nvt -ntmpi 4 -ntomp 14 -pin off >/dev/null 2>&1
taskset -c $cpus $GMX grompp -f ../$MDP/npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol_md.top -n index.ndx -o npt.tpr -maxwarn 3 >/dev/null 2>&1
taskset -c $cpus $GMX mdrun -deffnm npt -ntmpi 4 -ntomp 14 -pin off >/dev/null 2>&1
echo "== $d 平衡完成（seed=$seed）=="
