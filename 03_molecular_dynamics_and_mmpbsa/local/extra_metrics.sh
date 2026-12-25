#!/bin/bash
# extra_metrics.sh —— 试点补充指标：蛋白 Cα RMSD、配体重原子 RMSD、Zn 位移
set +u
export GMX_MAXBACKUP=-1
GMX=/home/user/miniconda3/envs/ntmd/bin/gmx
PY=/home/user/miniconda3/envs/ntmd/bin/python
cd "$(dirname "$0")" || exit 1
mkdir -p logs

echo "=== 蛋白 Cα RMSD（相对能量最小化结构）==="
$GMX select -s md.tpr -select 'name CA' -on ca.ndx > logs/31_sel_ca.log 2>&1
$GMX rms -s em.tpr -f md.xtc -n ca.ndx -o ca_rmsd.xvg -tu ns > logs/32_rms_ca.log 2>&1
$PY - <<'EOF'
v=[]
for line in open("ca_rmsd.xvg"):
    s=line.strip()
    if not s or s[0] in "#@": continue
    f=s.split(); v.append((float(f[0]), float(f[1])*10.0))
if v:
    d=[x[1] for x in v]
    print("  帧数 %d，均值 %.2f Å，末帧 %.2f Å，最大 %.2f Å" % (len(d), sum(d)/len(d), d[-1], max(d)))
EOF

echo "=== 配体重原子 RMSD（相对能量最小化结构）==="
$GMX select -s md.tpr -select 'resname COX and not name H*' -on lig.ndx > logs/33_sel_lig.log 2>&1
$GMX rms -s em.tpr -f md.xtc -n lig.ndx -o lig_rmsd.xvg -tu ns > logs/34_rms_lig.log 2>&1
$PY - <<'EOF'
v=[]
for line in open("lig_rmsd.xvg"):
    s=line.strip()
    if not s or s[0] in "#@": continue
    f=s.split(); v.append((float(f[0]), float(f[1])*10.0))
if v:
    d=[x[1] for x in v]
    print("  帧数 %d，均值 %.2f Å，末帧 %.2f Å，最大 %.2f Å" % (len(d), sum(d)/len(d), d[-1], max(d)))
EOF
