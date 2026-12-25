#!/bin/bash
# run_pilot.sh —— 2AW1（Valdecoxib 阴离子 – CA2 – Zn2+）10 ns 配位试点
# 目的只有一个：在 amber99sb-ildn 的非键 Zn 模型下，Zn–His3 与 Zn–N(配体-) 能否自己站住。
# 全部参数写死，不依赖 conda activate；GROMACS 用绝对路径。

set +u
export GMX_MAXBACKUP=-1
export OMP_NUM_THREADS=14
GMX=/home/user/miniconda3/envs/ntmd/bin/gmx
PY=/home/user/miniconda3/envs/ntmd/bin/python
NT="-ntmpi 4 -ntomp 14"

log() { echo "[$(date '+%F %T')] $*"; }

cd "$(dirname "$0")" || exit 1
mkdir -p logs

log "STAGE 0 组装复合物"
cp -f ../prot/topol.top ../prot/posre.itp ./ || exit 1
cp -f ../lig/COX.acpype/COX_GMX.itp ./ || exit 1
$PY build_complex.py ../prot/prot.gro ../lig/cox.mol2 COX_GMX.itp ../prot/protein.pdb \
    complex.gro topol.top > logs/00_build.log 2>&1 || { log "组装失败"; exit 1; }
tail -3 logs/00_build.log

log "STAGE 1 建盒与溶剂化"
$GMX editconf -f complex.gro -o box.gro -c -d 1.2 -bt dodecahedron > logs/01_box.log 2>&1 || exit 1
$GMX solvate -cp box.gro -cs spc216.gro -o solv.gro -p topol.top > logs/02_solvate.log 2>&1 || exit 1
grep -A3 "Number of solvent" logs/02_solvate.log

log "STAGE 2 加离子"
$GMX grompp -f em.mdp -c solv.gro -p topol.top -o ions.tpr -po ions_mdout.mdp \
    > logs/03_grompp_ions.log 2>&1 || { log "grompp(ions) 失败"; tail -20 logs/03_grompp_ions.log; exit 1; }
echo SOL | $GMX genion -s ions.tpr -o ions.gro -p topol.top -pname NA -nname CL \
    -neutral -conc 0.15 > logs/04_genion.log 2>&1 || { log "genion 失败"; exit 1; }
grep -E "Will try to add|Added" logs/04_genion.log

log "STAGE 3 生成 index"
$PY make_index.py ions.gro n_solute.txt index.ndx > logs/05_index.log 2>&1 || { log "index 失败"; exit 1; }
cat logs/05_index.log
NTOT=$(( $(sed -n '2p' ions.gro) ))
log "体系总原子 $NTOT"

log "STAGE 4 能量最小化"
$GMX grompp -f em.mdp -c ions.gro -p topol.top -n index.ndx -o em.tpr -po em_mdout.mdp \
    > logs/06_grompp_em.log 2>&1 || { log "grompp(em) 失败"; tail -30 logs/06_grompp_em.log; exit 1; }
$GMX mdrun -deffnm em $NT > logs/07_mdrun_em.log 2>&1 || { log "em 失败"; tail -20 logs/07_mdrun_em.log; exit 1; }
grep -E "Maximum force|Potential Energy" em.log | tail -3

log "STAGE 5 NVT 100 ps"
$GMX grompp -f nvt.mdp -c em.gro -r em.gro -p topol.top -n index.ndx -o nvt.tpr -po nvt_mdout.mdp \
    > logs/08_grompp_nvt.log 2>&1 || { log "grompp(nvt) 失败"; tail -30 logs/08_grompp_nvt.log; exit 1; }
$GMX mdrun -deffnm nvt $NT > logs/09_mdrun_nvt.log 2>&1 || { log "nvt 失败"; exit 1; }

log "STAGE 6 NPT 100 ps"
$GMX grompp -f npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -n index.ndx -o npt.tpr -po npt_mdout.mdp \
    > logs/10_grompp_npt.log 2>&1 || { log "grompp(npt) 失败"; tail -30 logs/10_grompp_npt.log; exit 1; }
$GMX mdrun -deffnm npt $NT > logs/11_mdrun_npt.log 2>&1 || { log "npt 失败"; exit 1; }

log "STAGE 7 正式 10 ns"
$GMX grompp -f md_pilot.mdp -c npt.gro -t npt.cpt -p topol.top -n index.ndx -o md.tpr -po md_mdout.mdp \
    > logs/12_grompp_md.log 2>&1 || { log "grompp(md) 失败"; tail -30 logs/12_grompp_md.log; exit 1; }
T0=$(date +%s)
$GMX mdrun -deffnm md $NT > logs/13_mdrun_md.log 2>&1
RC=$?
T1=$(date +%s)
echo "$(( T1 - T0 ))" > wall_seconds.txt
log "mdrun RC=$RC，墙钟 $(( T1 - T0 )) s"

log "STAGE 8 配位距离分析"
$GMX pairdist -s md.tpr -f md.xtc -n index.ndx \
    -ref 'group "ZN"' -sel 'group "CORD"' -o cord_mean.xvg -oall cord.xvg -max 6.0 \
    > logs/14_pairdist.log 2>&1 || log "pairdist 失败"
$PY analyze_cord.py cord.xvg index.ndx > logs/15_analyze.log 2>&1 || log "分析失败"
cat logs/15_analyze.log
log "PILOT_DONE"
