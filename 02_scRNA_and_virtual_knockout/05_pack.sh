#!/bin/bash
set -euo pipefail
source /home/user/miniconda3/etc/profile.d/conda.sh
W=/home/user/haph_nettox/scTenifoldKnk_20261225
P="$W/A案_scTenifoldKnk_补齐包"
rm -rf "$P"
mkdir -p "$P/diffRegulation" "$P/enrichment" "$P/inputs" "$P/scripts"
cp "$W/res/ko_summary.tsv" "$P/"
cp "$W"/res/diffRegulation/*_diffRegulation.tsv "$P/diffRegulation/"
cp "$W"/res/enrichment/*.tsv "$P/enrichment/"
cp "$W"/inputs/*.txt "$P/inputs/"
cp "$W/scripts/02_run_ko.R" "$W/scripts/03_enrich.R" "$W/scripts/04_summarize.R" \
   "$W/scripts/runR.sh" "$W/scripts/runR_renv.sh" "$P/scripts/"
cp "$W/scripts/05_pack.sh" "$P/scripts/" 2>/dev/null || true

conda activate plsc_r
export PATH=/home/user/miniconda3/envs/plsc_r/bin:$PATH
Rscript -e 'writeLines(capture.output(sessionInfo()), commandArgs(TRUE)[1])' --args "$P/sessionInfo_plsc_r.txt"
Rscript -e 'cat("scTenifoldKnk:", as.character(packageVersion("scTenifoldKnk")), "\n"); cat("scTenifoldNet:", as.character(packageVersion("scTenifoldNet")), "\n"); cat("R:", R.version.string, "\n")' >> "$P/sessionInfo_plsc_r.txt"

conda activate renv
export PATH=/home/user/miniconda3/envs/renv/bin:$PATH
Rscript -e 'writeLines(capture.output(sessionInfo()), commandArgs(TRUE)[1])' --args "$P/sessionInfo_renv.txt"
Rscript -e 'cat("clusterProfiler:", as.character(packageVersion("clusterProfiler")), "\n"); cat("org.Hs.eg.db:", as.character(packageVersion("org.Hs.eg.db")), "\n"); cat("R:", R.version.string, "\n")' >> "$P/sessionInfo_renv.txt"

find "$P" -type f | sort
echo "FILES: $(find "$P" -type f | wc -l)"
