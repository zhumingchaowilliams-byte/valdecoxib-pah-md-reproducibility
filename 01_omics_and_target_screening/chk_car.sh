#!/bin/bash
cd ~/haph_nettox/data/raw || exit 1
echo "=== GPL1355 中包含 Car2/Car4/Car9/Car12 的行 ==="
zcat GPL1355.annot.gz | awk -F'\t' 'index($3,"Car")==1 {print $1"\t"$3}' | sort -u | head -20
echo "=== 精确匹配计数 ==="
for g in Car1 Car2 Car4 Car9 Car12 Ca1 Ca2; do
  n=$(zcat GPL1355.annot.gz | awk -F'\t' -v g="$g" '$3==g{n++} END{print n+0}')
  echo "$g : $n"
done
echo "=== GSE8078 矩阵前 3 个基因行（看 ID 形态）==="
zcat GSE8078_series_matrix.txt.gz | sed -n '30,34p' | cut -c1-100
echo "=== GSE8078 中 Car2 的探针是否存在 ==="
zcat GSE8078_series_matrix.txt.gz | awk -F'\t' '$1=="1387044_at"{print "found probe 1387044_at"}'
