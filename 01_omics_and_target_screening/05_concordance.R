#!/usr/bin/env Rscript
# 05_concordance.R —— 低氧端跨数据集一致性（GSE159668 vs GSE8078）
# 目的：两个独立大鼠低氧肺实验均无 FDR<0.05 基因（n=3/4），因此低氧基因集不能靠单数据集 FDR 定义，
#       必须证明两套数据在全转录组水平方向一致，再以"两数据集同向且各自名义显著"作为定义规则。
suppressPackageStartupMessages({ library(data.table) })
BASE <- Sys.getenv("HAPH_BASE", "/home/user/haph_nettox")
GS <- file.path(BASE, "genesets"); RES <- file.path(BASE, "results")
LOG <- file.path(BASE, "logs/ISSUES.md")
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", sep = "")
issue <- function(tag, msg) cat(sprintf("- **%s** %s: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M"), tag, msg),
                                 file = LOG, append = TRUE)

a <- fread(file.path(GS, "hypoxia_lung_full.tsv"))            # GSE159668
b <- fread(file.path(RES, "gse8078_hypoxia_full.tsv"))       # GSE8078
say("GSE159668 基因 ", nrow(a), "；GSE8078 基因 ", nrow(b))
com <- intersect(a$symbol, b$symbol)
say("共同基因 ", length(com))
A <- a[match(com, a$symbol), ]; B <- b[match(com, b$symbol), ]

## 全转录组方向一致性
rt <- cor(A$t, B$t, method = "spearman")
rl <- cor(A$logFC, B$logFC, method = "pearson")
say(sprintf("t 统计量 Spearman rho = %.4f；logFC Pearson r = %.4f（n=%d）", rt, rl, length(com)))

## 名义显著的同向基因数
sigA <- A$P.Value < 0.05; sigB <- B$P.Value < 0.05
same <- sign(A$logFC) == sign(B$logFC)
nA <- sum(sigA); nB <- sum(sigB)
nAB_same <- sum(sigA & sigB & same)
nAB_opp  <- sum(sigA & sigB & !same)
say(sprintf("GSE159668 名义 P<0.05: %d (%.3f)；GSE8078: %d (%.3f)", nA, nA / length(com), nB, nB / length(com)))
say(sprintf("两者均名义显著且同向: %d；同显著反向: %d", nAB_same, nAB_opp))

## 随机期望：按各自显著数与方向随机组合下的同向重叠期望
pA <- nA / length(com); pB <- nB / length(com)
exp_same <- length(com) * pA * pB * 0.5
say(sprintf("随机期望同向重叠 %.1f；实测 %d，倍数 %.2f", exp_same, nAB_same, nAB_same / exp_same))
pv <- phyper(nAB_same - 1, nA, length(com) - nA, nB, lower.tail = FALSE)
say(sprintf("超几何检验 P = %.3e", pv))

## 方向性置换检验（打乱 B 的符号，保留显著基因数）
set.seed(20260901); Bt <- 1000
null_cnt <- numeric(Bt)
sgnB <- sign(B$logFC)
for (i in seq_len(Bt)) {
  s <- sample(sgnB)
  null_cnt[i] <- sum(sigA & sigB & sign(A$logFC) == s)
}
say(sprintf("符号置换零分布 均值 %.1f，SD %.1f，P = %.4f",
            mean(null_cnt), sd(null_cnt), (sum(null_cnt >= nAB_same) + 1) / (Bt + 1)))

## 2×2 交叉表（top200 层面，用于图）
topn <- 200
au <- head(A$symbol[order(-A$t)], topn); ad <- head(A$symbol[order(A$t)], topn)
bu <- head(B$symbol[order(-B$t)], topn); bd <- head(B$symbol[order(B$t)], topn)
tab <- data.frame(
  比较 = c("159668上调 ∩ 8078上调", "159668上调 ∩ 8078下调",
           "159668下调 ∩ 8078上调", "159668下调 ∩ 8078下调"),
  重叠 = c(length(intersect(au, bu)), length(intersect(au, bd)),
           length(intersect(ad, bu)), length(intersect(ad, bd))))
print(tab)

## 同向重叠的超几何 P（背景 = 全部共同基因，命中集 = 各自 top200）
hg <- function(k, n1, n2, N) phyper(k - 1, n1, N - n1, n2, lower.tail = FALSE)
tab$P <- c(hg(tab$重叠[1], topn, topn, length(com)), hg(tab$重叠[2], topn, topn, length(com)),
           hg(tab$重叠[3], topn, topn, length(com)), hg(tab$重叠[4], topn, topn, length(com)))
print(tab)
fwrite(tab, file.path(RES, "hypoxia_concordance_top200.tsv"), sep = "\t")

## 定义低氧响应基因集：两数据集同向且均名义 P<0.05
hyp <- data.frame(symbol = com[sigA & sigB & same],
                  t_159668 = A$t[sigA & sigB & same], logFC_159668 = A$logFC[sigA & sigB & same],
                  t_8078 = B$t[sigA & sigB & same], logFC_8078 = B$logFC[sigA & sigB & same])
hyp$dir <- ifelse(hyp$logFC_159668 > 0, "up", "down")
hyp <- hyp[order(-(abs(hyp$t_159668) + abs(hyp$t_8078))), ]
say("低氧响应基因集（双数据集同向 + 均名义 P<0.05）: ", nrow(hyp),
    "（上调 ", sum(hyp$dir == "up"), "，下调 ", sum(hyp$dir == "down"), "）")
fwrite(hyp, file.path(GS, "hypoxia_core.tsv"), sep = "\t")
fwrite(hyp[hyp$dir == "up", ], file.path(GS, "hypoxia_core_up.tsv"), sep = "\t")
fwrite(hyp[hyp$dir == "down", ], file.path(GS, "hypoxia_core_down.tsv"), sep = "\t")

issue("低氧基因集", sprintf(paste0("GSE159668 与 GSE8078 全转录组 t 统计量 Spearman rho=%.4f，logFC Pearson r=%.4f（n=%d）；",
      "两者均名义 P<0.05 且同向 %d 个，随机期望 %.1f，超几何 P=%.2e，符号置换 P=%.4f。",
      "两数据集均无 FDR<0.05 基因，故低氧响应集按'双数据集同向 + 各自名义 P<0.05'定义，得 %d 个（上 %d、下 %d）"),
      rt, rl, length(com), nAB_same, exp_same, pv, (sum(null_cnt >= nAB_same) + 1) / (Bt + 1),
      nrow(hyp), sum(hyp$dir == "up"), sum(hyp$dir == "down")))
say("完成")
