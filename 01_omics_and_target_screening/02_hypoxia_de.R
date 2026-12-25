#!/usr/bin/env Rscript
# 02_hypoxia_de.R (v3, 2026-12-07)
# 修正：废除 toupper() 暴力映射，改用 babelgene 直系同源表。
#       大鼠 Car2 经 toupper 得 CAR2，在人类符号中不存在，导致碳酸酐酶整族（CA2/CA4/CA9/CA12）
#       被误判为"未测及"。本版按同源表映射。
# 映射规则：一鼠对多人 → 取 support_n 最高者；多鼠对一人 → 取 AveExpr 最高者。
suppressPackageStartupMessages({
  library(data.table); library(limma); library(babelgene)
})
BASE <- Sys.getenv("HAPH_BASE", "/home/user/haph_nettox")
RAW  <- file.path(BASE, "data/raw"); GS <- file.path(BASE, "genesets")
LOG  <- file.path(BASE, "logs/ISSUES.md")
say  <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", sep = "")
issue<- function(tag, msg) cat(sprintf("- **%s** %s: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M"), tag, msg),
                                 file = LOG, append = TRUE)

d <- fread(file.path(RAW, "GSE159668_mRNA.txt.gz"), sep = "\t", header = TRUE)
if (ncol(d) > 8) d <- d[, 1:8, with = FALSE]
setnames(d, c("Gene_ID", "symbol", "Con1", "Con2", "Con3", "HPH1", "HPH2", "HPH3"))
d <- d[!is.na(symbol) & symbol != ""]
say("原始行数: ", nrow(d))

m <- as.matrix(d[, .(Con1, Con2, Con3, HPH1, HPH2, HPH3)])
rownames(m) <- d$symbol
if (anyDuplicated(rownames(m))) {
  m <- rowsum(m, rownames(m)) / as.numeric(table(rownames(m))[unique(rownames(m))])
  say("合并重复符号后: ", nrow(m))
}
cs <- colSums(m)
if (all(cs < 2)) { m <- m * 1e6; say("判定为分数，已转 TPM") } else { say("判定已是 TPM/FPKM 量级") }
keep <- rowSums(m >= 1) >= 3
say("表达过滤后基因数: ", sum(keep))
m <- m[keep, , drop = FALSE]

lm2 <- log2(m + 1)
grp <- factor(c(rep("Con", 3), rep("HPH", 3)), levels = c("Con", "HPH"))
design <- model.matrix(~0 + grp); colnames(design) <- c("Con", "HPH")
fit <- eBayes(contrasts.fit(lmFit(lm2, design), makeContrasts(HPH - Con, levels = design)), trend = TRUE)
tt <- topTable(fit, number = Inf, sort.by = "t")
tt$symbol_rat <- rownames(tt)
say("大鼠基因层: ", nrow(tt))

## ---------- 同源映射（替代 toupper）----------
rats <- tt$symbol_rat
om <- as.data.table(orthologs(genes = rats, species = "rat", human = FALSE))
om[, support_n := as.integer(support_n)]
say("babelgene 返回 ", nrow(om), " 条同源关系，覆盖大鼠符号 ", uniqueN(om$symbol), "/", length(rats))
## 一鼠对多人：取 support_n 最高（并列取 human_symbol 字典序，保证可复现）
setorder(om, symbol, -support_n, human_symbol)
one <- om[!duplicated(symbol)]
n_multi <- om[, .N, by = symbol][N > 1, .N]
say(sprintf("一对多的大鼠符号 %d 个（已取 support_n 最高者）", n_multi))
say(sprintf("大鼠符号比对上的比例: %.3f (%d/%d)", uniqueN(one$symbol) / length(rats), uniqueN(one$symbol), length(rats)))

tt <- as.data.frame(tt)
tt$symbol <- one$human_symbol[match(tt$symbol_rat, one$symbol)]
n_ok <- sum(!is.na(tt$symbol))
say(sprintf("并入人符号: %d/%d (%.3f)", n_ok, nrow(tt), n_ok / nrow(tt)))
issue("映射", sprintf(paste0("GSE159668 大鼠→人改用 babelgene 同源表（非大小写转换）。大鼠符号 %d 个，比对到 %d 个，其中一对多 %d 个（取 support_n 最高者）；",
      "最终 %d 个基因获得人符号（%.3f）。此前 toupper 映射会丢失 Car1/Car2/Car4/Car9/Car12 等命名不同但确为直系同源的基因"),
      length(rats), uniqueN(one$symbol), n_multi, n_ok, n_ok / nrow(tt)))

tt <- tt[!is.na(tt$symbol), ]
## 多鼠对一人：取 AveExpr 最高者
tt <- tt[order(-tt$AveExpr), ]
tt <- tt[!duplicated(tt$symbol), ]
tt <- tt[order(-tt$t), ]
say("去重后人源基因数: ", nrow(tt))

for (g in c("CA1","CA2","CA4","CA5B","CA9","CA12","PTGS1","PTGS2")) {
  r <- tt[tt$symbol == g, ]
  if (nrow(r)) say(sprintf("  %s <- %s  t=%.2f P=%.3g", g, r$symbol_rat[1], r$t[1], r$P.Value[1]))
  else         say(sprintf("  %s 未在大鼠数据中获得", g))
}

N <- 200
up <- tt[tt$t > 0, ]; up <- head(up[order(-up$t), ], N)
dn <- tt[tt$t < 0, ]; dn <- head(dn[order(dn$t), ], N)
say("低氧上调取 ", nrow(up), " 个，下调取 ", nrow(dn), " 个")
say("上调前 10: ", paste(up$symbol[1:min(10, nrow(up))], collapse = ","))
say("下调前 10: ", paste(dn$symbol[1:min(10, nrow(dn))], collapse = ","))
say("通过 FDR<0.05 的基因数: ", sum(tt$adj.P.Val < 0.05))

COLS <- c("symbol","symbol_rat","logFC","AveExpr","t","P.Value","adj.P.Val")
fwrite(up[, COLS], file.path(GS, "hypoxia_lung_up.tsv"), sep = "\t")
fwrite(dn[, COLS], file.path(GS, "hypoxia_lung_down.tsv"), sep = "\t")
fwrite(tt[, COLS], file.path(GS, "hypoxia_lung_full.tsv"), sep = "\t")
say("完成")
