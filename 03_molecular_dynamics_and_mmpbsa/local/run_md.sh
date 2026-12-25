#!/bin/bash
# run_md.sh —— 承接已完成的建盒/溶剂化/加离子，执行 index → em → nvt → npt → 10 ns
# 用法： nohup bash run_md.sh > pilot.log 2>&1 &

set +u
export GMX_MAXBACKUP=-1
export OMP_NUM_THREADS=14
GMX=/home/user/miniconda3/envs/ntmd/bin/gmx
PY=/home/user/miniconda3/envs/ntmd/bin/python
NT="-ntmpi 4 -ntomp 14"

log() { echo "[$(date '+%F %T')] $*"; }
cd "$(dirname "$0")" || exit 1
mkdir -p logs

log "STAGE 3 index"
$PY make_index.py ions.gro n_solute.txt index.ndx > logs/05_index.log 2>&1 || { log "index 失败"; exit 1; }
cat logs/05_index.log

log "STAGE 4 em"
$GMX grompp -f em.mdp -c ions.gro -p topol.top -n index.ndx -o em.tpr -po em_mdout.mdp \
    > logs/06_grompp_em.log 2>&1 || { log "grompp(em) 失败"; tail -30 logs/06_grompp_em.log; exit 1; }
$GMX mdrun -deffnm em $NT > logs/07_mdrun_em.log 2>&1 || { log "em 失败"; tail -20 logs/07_mdrun_em.log; exit 1; }
grep -E "Maximum force" em.log | tail -2

log "STAGE 5 nvt 100 ps"
$GMX grompp -f nvt.mdp -c em.gro -r em.gro -p topol.top -n index.ndx -o nvt.tpr -po nvt_mdout.mdp \
    > logs/08_grompp_nvt.log 2>&1 || { log "grompp(nvt) 失败"; tail -30 logs/08_grompp_nvt.log; exit 1; }
$GMX mdrun -deffnm nvt $NT > logs/09_mdrun_nvt.log 2>&1 || { log "nvt 失败"; exit 1; }
log "NVT 完成"

log "STAGE 6 npt 100 ps"
$GMX grompp -f npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -n index.ndx -o npt.tpr -po npt_mdout.mdp \
    > logs/10_grompp_npt.log 2>&1 || { log "grompp(npt) 失败"; tail -30 logs/10_grompp_npt.log; exit 1; }
$GMX mdrun -deffnm npt $NT > logs/11_mdrun_npt.log 2>&1 || { log "npt 失败"; exit 1; }
log "NPT 完成"

log "STAGE 7 md 10 ns"
$GMX grompp -f md_pilot.mdp -c npt.gro -t npt.cpt -p topol.top -n index.ndx -o md.tpr -po md_mdout.mdp \
    > logs/12_grompp_md.log 2>&1 || { log "grompp(md) 失败"; tail -30 logs/12_grompp_md.log; exit 1; }
T0=$(date +%s)
$GMX mdrun -deffnm md $NT > logs/13_mdrun_md.log 2>&1
RC=$?
T1=$(date +%s)
echo "$(( T1 - T0 ))" > wall_seconds.txt
log "mdrun RC=$RC 墙钟 $(( T1 - T0 )) s"

log "STAGE 8 配位距离"
$GMX pairdist -s md.tpr -f md.xtc -n index.ndx \
    -ref 'group "ZN"' -sel 'group "CORD"' -o cord_mean.xvg -oall cord.xvg -max 6.0 \
    > logs/14_pairdist.log 2>&1 || log "pairdist 失败"
$PY analyze_cord.py cord.xvg index.ndx > logs/15_analyze.log 2>&1 || log "分析失败"
cat logs/15_analyze.log
log "PILOT_DONE"
