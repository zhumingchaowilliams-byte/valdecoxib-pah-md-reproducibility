#!/usr/bin/env Rscript
suppressPackageStartupMessages({ library(data.table) })
RAW <- "/home/user/haph_nettox/data/raw"

cat("=== GSE8078: GPL1355 中 Car5b/Car12 的探针 ===\n")
ann <- fread(file.path(RAW,"GPL1355.annot.gz"), skip=grep("platform_table_begin",
             readLines(gzfile(file.path(RAW,"GPL1355.annot.gz"),"r"), n=40, warn=FALSE))[1],
             sep="\t", header=TRUE, quote="", fill=TRUE)
for (g in c("Car5b","Car12","Car9","Car2")) {
  hit <- ann[ann[["Gene symbol"]] %in% g, c("ID","Gene symbol")]
  cat(g, ": probe", if (nrow(hit)) paste(hit$ID, collapse=",") else "无", "\n")
}

cat("\n=== GSE159668 原始表中 Car9/Car12/Car5b ===\n")
d <- fread(file.path(RAW,"GSE159668_mRNA.txt.gz"), sep="\t", header=TRUE)
if (ncol(d) > 8) d <- d[, 1:8, with=FALSE]
setnames(d, c("Gene_ID","symbol","Con1","Con2","Con3","HPH1","HPH2","HPH3"))
for (g in c("Car5b","Car9","Car12","Car2")) {
  r <- d[symbol == g]
  if (nrow(r)) cat(g, ": 均值", paste(signif(as.numeric(r[1, 3:8]),3), collapse=","),
                   " 通过(>=1 三样本):", sum(as.numeric(r[1,3:8]) >= 1) >= 3, "\n")
  else cat(g, ": 不在原始表\n")
}

cat("\n=== babelgene 是否含 Car12 → CA12 ===\n")
suppressPackageStartupMessages(library(babelgene))
m <- orthologs(genes=c("Car12","Car5b","Car9"), species="rat", human=FALSE)
print(m[, c("human_symbol","symbol","support_n")])
