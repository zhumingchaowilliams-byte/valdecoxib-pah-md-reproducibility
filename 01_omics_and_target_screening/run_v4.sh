#!/usr/bin/env bash
# run_v4.sh —— 2026-12-07 重跑链：06 合并 → 07 GSEA → 03 疾病端 WGCNA → 08 靶点可及性
# 不激活 conda：环境里的 GMXRC 在严格模式下会报 unbound variable，直接用绝对路径
set +u
cd /home/user/haph_nettox
export PATH=/home/user/miniconda3/envs/renv/bin:$PATH
export R_LIBS_USER=/home/user/miniconda3/envs/renv/lib/R/library
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8

RS=/home/user/miniconda3/envs/renv/bin/Rscript
[ -x "$RS" ] || { echo "Rscript 不存在: $RS"; exit 127; }

run() {
  local tag="$1"; shift
  echo "=== [$(date '+%F %T')] START $tag ==="
  "$@" > "logs/${tag}.log" 2>&1
  local rc=$?
  echo "=== [$(date '+%F %T')] END $tag rc=$rc ==="
  if [ $rc -ne 0 ]; then echo "!!! $tag FAILED，后续中止"; tail -30 "logs/${tag}.log"; exit $rc; fi
}

run meta4    "$RS" scripts/06_meta_hypoxia.R
run gsea4    "$RS" scripts/07_gsea_hypoxia.R
run disease4 "$RS" scripts/03_disease_de_wgcna.R
run avail3   "$RS" scripts/08_target_availability.R
echo "=== [$(date '+%F %T')] ALL DONE ==="
