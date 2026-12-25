#!/bin/bash
cd ~/ntmd_runs/A案_MD_batch1/eto_ca12_wall || exit 1
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ntmd
C=28-41,84-97
python ../make_index.py em.gro index.ndx
sed "s/^gen-seed.*/gen-seed          = 104/" ../mdp/nvt.mdp > nvt_run.mdp
taskset -c $C gmx grompp -f nvt_run.mdp -c em.gro -r em.gro -p topol_md.top -n index.ndx -o nvt.tpr -maxwarn 3 >/dev/null 2>&1
taskset -c $C gmx mdrun -deffnm nvt -ntmpi 2 -ntomp 14 -pin off >/dev/null 2>&1
taskset -c $C gmx grompp -f ../mdp/npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol_md.top -n index.ndx -o npt.tpr -maxwarn 3 >/dev/null 2>&1
taskset -c $C gmx mdrun -deffnm npt -ntmpi 2 -ntomp 14 -pin off >/dev/null 2>&1
echo "壁体系平衡完成"
