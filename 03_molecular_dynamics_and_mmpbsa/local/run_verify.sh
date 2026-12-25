#!/bin/bash
# run_verify.sh —— 补齐 1-3 排除后的 2 ns 快速验证
# 目标：Zn–N1 回到 1.915 Å 附近，1.8–2.4 Å 占比 >95%
set +u
export GMX_MAXBACKUP=-1
export OMP_NUM_THREADS=14
GMX=/home/user/miniconda3/envs/ntmd/bin/gmx
PY=/home/user/miniconda3/envs/ntmd/bin/python
NT="-ntmpi 8 -ntomp 14"

log() { echo "[$(date '+%F %T')] $*"; }
cd "$(dirname "$0")" || exit 1
mkdir -p logs2

log "STEP 1 重建拓扑（含 1-3 排除）"
cp -f ../md/topol.top topol_v7.top
printf "\n; Zn 键合配位模型：1-2 + 1-3 排除\n#include \"zn_bonded7.itp\"\n" >> topol_v7.top

log "STEP 2 em"
$GMX grompp -f em.mdp -c ions.gro -p topol_v7.top -n index.ndx -o v7_em.tpr -po v7_em_mdout.mdp \
    > logs2/01_grompp_em.log 2>&1 || { log "grompp(em) 失败"; tail -20 logs2/01_grompp_em.log; exit 1; }
$GMX mdrun -deffnm v7_em $NT > logs2/02_mdrun_em.log 2>&1 || { log "em 失败"; exit 1; }
grep "Maximum force" v7_em.log | tail -1

log "STEP 3 nvt 100 ps"
$GMX grompp -f nvt.mdp -c v7_em.gro -r v7_em.gro -p topol_v7.top -n index.ndx -o v7_nvt.tpr -po v7_nvt_mdout.mdp \
    > logs2/03_grompp_nvt.log 2>&1 || { log "grompp(nvt) 失败"; exit 1; }
$GMX mdrun -deffnm v7_nvt $NT > logs2/04_mdrun_nvt.log 2>&1 || { log "nvt 失败"; exit 1; }

log "STEP 4 npt 100 ps"
$GMX grompp -f npt.mdp -c v7_nvt.gro -r v7_nvt.gro -t v7_nvt.cpt -p topol_v7.top -n index.ndx -o v7_npt.tpr -po v7_npt_mdout.mdp \
    > logs2/05_grompp_npt.log 2>&1 || { log "grompp(npt) 失败"; exit 1; }
$GMX mdrun -deffnm v7_npt $NT > logs2/06_mdrun_npt.log 2>&1 || { log "npt 失败"; exit 1; }

log "STEP 5 2 ns 验证"
$GMX grompp -f md_pilot.mdp -c v7_npt.gro -t v7_npt.cpt -p topol_v7.top -n index.ndx -o v7_md.tpr -po v7_md_mdout.mdp \
    > logs2/07_grompp_md.log 2>&1 || { log "grompp(md) 失败"; exit 1; }
$GMX mdrun -deffnm v7_md $NT -nsteps 1000000 > logs2/08_mdrun_md.log 2>&1
log "mdrun RC=$?"

log "STEP 6 配位分析"
$GMX pairdist -s v7_md.tpr -f v7_md.xtc -n index.ndx \
    -ref 'group "ZN"' -sel 'group "CORD"' \
    -refgrouping none -selgrouping none -o v7_cord.xvg -cutoff 8.0 \
    > logs2/09_pairdist.log 2>&1
$PY analyze_cord.py v7_cord.xvg index.ndx
log "VERIFY_DONE"
