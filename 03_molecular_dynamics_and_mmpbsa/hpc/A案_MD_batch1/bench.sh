#!/bin/bash
cd ~/ntmd_runs/A案_MD_batch1 || exit 1
source ~/miniconda3/etc/profile.d/conda.sh
conda activate ntmd
GMX=gmx
W=bench; rm -rf $W; mkdir -p $W; cd $W

sed "s/^nsteps.*/nsteps = 100000/" ../mdp/md.mdp > bench.mdp
$GMX grompp -f bench.mdp -c ../val_ca12/em.gro -p ../val_ca12/topol_md.top \
    -n ../val_ca12/index.ndx -o b.tpr -maxwarn 3 >/dev/null 2>&1
[ -f b.tpr ] || { echo "grompp 失败"; exit 1; }

echo "### A 单任务 112 线程（8x14，跨双路）"
taskset -c 0-111 $GMX mdrun -s b.tpr -deffnm a112 -ntmpi 8 -ntomp 14 -pin on >/dev/null 2>&1
grep -E "^Performance:" a112.log | tail -1

echo "### B 双任务各 56 线程（4x14，分插槽绑核）"
taskset -c 0-27,56-83 $GMX mdrun -s b.tpr -deffnm b1 -ntmpi 4 -ntomp 14 -pin on >/dev/null 2>&1 &
p1=$!
taskset -c 28-55,84-111 $GMX mdrun -s b.tpr -deffnm b2 -ntmpi 4 -ntomp 14 -pin on >/dev/null 2>&1 &
p2=$!
wait $p1 $p2
echo -n "  b1 "; grep -E "^Performance:" b1.log | tail -1
echo -n "  b2 "; grep -E "^Performance:" b2.log | tail -1
