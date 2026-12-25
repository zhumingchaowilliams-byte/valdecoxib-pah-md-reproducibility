#!/bin/bash
# analyze_zn.sh <体系目录> <重复号> <Zn> <伙伴1> <伙伴2> <伙伴3> [伙伴4...]
# 输出 Zn 与各伙伴的距离时间序列统计
set -e
sys=$1; rep=$2; shift 2
zn=$1; shift
cd "$sys/r$rep"
sel=""
for a in "$@"; do sel="$sel \"atomnr $zn plus atomnr $a\""; done
eval $GMX distance -s md.tpr -f md.xtc -select $sel -oav av.xvg -oall all.xvg >/dev/null 2>&1
for f in av*.xvg; do
  grep -v "^[#@]" $f | awk -v F=$f '{n++; s+=$2; if(n==1||$2<mn)mn=$2; if($2>mx)mx=$2} END{printf "  %-10s 均值 %.3f nm  范围 %.3f-%.3f\n", F, s/n, mn, mx}'
done
