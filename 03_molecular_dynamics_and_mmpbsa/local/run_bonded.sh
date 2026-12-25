#!/bin/bash
# run_bonded.sh —— 键合配位模型下的 2AW1 10 ns 试点
# 键合模型：Zn–N 四条非键项排除，改由 funct 6 约束键（b0 取晶体实测）+ N–Zn–N 谐振角
# 用法： nohup bash run_bonded.sh > bonded.log 2>&1 &

set +u
export GMX_MAXBACKUP=-1
export OMP_NUM_THREADS=14
GMX=/home/user/miniconda3/envs/ntmd/bin/gmx
PY=/home/user/miniconda3/envs/ntmd/bin/python
NT="-ntmpi 8 -ntomp 14"

log() { echo "[$(date '+%F %T')] $*"; }
cd "$(dirname "$0")" || exit 1
mkdir -p logs

log "STAGE 1 nvt 100 ps"
$GMX grompp -f nvt.mdp -c em.gro -r em.gro -p topol_f.top -n index.ndx -o nvt.tpr -po nvt_mdout.mdp \
    > logs/21_grompp_nvt.log 2>&1 || { log "grompp(nvt) 失败"; exit 1; }
$GMX mdrun -deffnm nvt $NT > logs/22_mdrun_nvt.log 2>&1 || { log "nvt 失败"; exit 1; }
log "NVT 完成"

log "STAGE 2 npt 100 ps"
$GMX grompp -f npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol_f.top -n index.ndx -o npt.tpr -po npt_mdout.mdp \
    > logs/23_grompp_npt.log 2>&1 || { log "grompp(npt) 失败"; exit 1; }
$GMX mdrun -deffnm npt $NT > logs/24_mdrun_npt.log 2>&1 || { log "npt 失败"; exit 1; }
log "NPT 完成"

log "STAGE 3 md 10 ns"
$GMX grompp -f md_pilot.mdp -c npt.gro -t npt.cpt -p topol_f.top -n index.ndx -o md.tpr -po md_mdout.mdp \
    > logs/25_grompp_md.log 2>&1 || { log "grompp(md) 失败"; exit 1; }
T0=$(date +%s)
$GMX mdrun -deffnm md $NT > logs/26_mdrun_md.log 2>&1
RC=$?
T1=$(date +%s)
echo "$(( T1 - T0 ))" > wall_seconds.txt
log "mdrun RC=$RC 墙钟 $(( T1 - T0 )) s"

log "STAGE 4 配位距离"
bash analyze.sh
log "BONDED_DONE"
