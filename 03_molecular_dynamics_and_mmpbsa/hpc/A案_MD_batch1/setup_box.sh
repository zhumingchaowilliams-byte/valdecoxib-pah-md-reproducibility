#!/bin/bash
# setup_box.sh <体系目录>  —— 建盒 → 溶剂化 → 加 0.15 M NaCl → 能量最小化
set -e
d=$1
GMX=${GMX:-gmx}
MDP=${MDP:-mdp}
cd "$d"

$GMX editconf -f complex.gro -o box.gro -bt dodecahedron -d 1.2 -c >/dev/null 2>&1
$GMX solvate -cp box.gro -cs spc216.gro -o solv.gro -p topol_md.top >/dev/null 2>&1

$GMX grompp -f ../$MDP/em.mdp -c solv.gro -p topol_md.top -o ions.tpr -maxwarn 3 >/dev/null 2>&1
echo SOL | $GMX genion -s ions.tpr -o ions.gro -p topol_md.top \
    -pname NA -nname CL -neutral -conc 0.15 >/dev/null 2>&1

$GMX grompp -f ../$MDP/em.mdp -c ions.gro -p topol_md.top -o em.tpr -maxwarn 3 >/dev/null 2>&1
$GMX mdrun -deffnm em -ntmpi 4 -ntomp 7 >/dev/null 2>&1

echo "== $d =="
grep -A8 "\[ molecules \]" topol_md.top | tail -6
tail -1 em.log | sed 's/^/  /'
grep -E "Potential Energy|Maximum force" em.log | tail -2 | sed 's/^/  /'
