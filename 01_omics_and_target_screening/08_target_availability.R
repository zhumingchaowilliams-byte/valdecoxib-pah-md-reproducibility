#!/usr/bin/env Rscript
# 08_target_availability.R (v3, 2026-12-07)
# 修正：①只读 coxib_class_targets.tsv，不再与 valdecoxib_targets.tsv rbind（原致 Valdecoxib 计数翻倍）；
#       ②沿用 01 的 best_nM/median_nM/n_valid 与亲和力分层；
#       ③低氧判定分主判定（|Z|>=1.96，名义 P<0.05）与探索性（1.28<=|Z|<1.96），不再把 P=0.09~0.19 表述为"显著"；
#       ④疾病端同时要求 adjP<0.05 与 |logFC|>0.585，与 03 的 DEG 定义一致；
#       ⑤WGCNA 模块排除 grey（ME0）。
suppressPackageStartupMessages({ library(data.table); library(fgsea) })
BASE <- Sys.getenv("HAPH_BASE", "/home/user/haph_nettox")
GS <- file.path(BASE, "genesets"); RES <- file.path(BASE, "results"); RAW <- file.path(BASE, "data/raw")
LOG <- file.path(BASE, "logs/ISSUES.md")
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", sep = "")
issue <- function(tag, msg) cat(sprintf("- **%s** %s: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M"), tag, msg),
                                 file = LOG, append = TRUE)

## ---- 靶点（单一来源，避免重复计数）----
tg <- fread(file.path(GS, "coxib_class_targets.tsv"))
say("人源单蛋白靶点记录 ", nrow(tg), "；唯一基因 ", uniqueN(tg$gene))
setorder(tg, gene, best_nM)
rep1 <- tg[!duplicated(gene), .(gene, best_nM, median_nM, n_valid, best_type, affinity_tier)]
agg  <- tg[, .(compounds = paste(sort(unique(compound)), collapse = ";"), n_comp = uniqueN(compound)), by = gene]
per  <- merge(rep1, agg, by = "gene")
say("主集(<=1000nM) ", per[best_nM <= 1000, .N], "；扩展集(<=10000nM) ", per[best_nM <= 10000, .N])

## ---- 低氧与疾病 ----
gmt <- gmtPathways(file.path(RAW, "h.all.v2023.2.Hs.symbols.gmt"))
hs  <- gmt$HALLMARK_HYPOXIA
mt  <- fread(file.path(RES, "hypoxia_meta_full.tsv"))
de  <- fread(file.path(RES, "pah_de_full.tsv"))
mod <- fread(file.path(RES, "pah_wgcna_modules_all.tsv"))
mod[module == "ME0", module := NA_character_]        # grey 不计模块归属

m <- merge(per, mt[, .(gene = symbol, k_rat = k, logFC_159668, t_159668, logFC_8078, t_8078,
                       Z_hyp = Z, P_hyp = P, agree)], by = "gene", all.x = TRUE)
m <- merge(m, de[, .(gene = symbol, logFC_pah = logFC, adjP_pah = adj.P.Val)], by = "gene", all.x = TRUE)
m <- merge(m, mod[, .(gene = symbol, module)], by = "gene", all.x = TRUE)
m[, in_hallmark := gene %in% hs]
m[is.na(k_rat), k_rat := 0L]

m[, evidence := fifelse(k_rat == 0, "未测及",
                fifelse(k_rat == 2 & agree %in% TRUE, "两套一致",
                fifelse(k_rat == 2, "两套相反", "单一数据集")))]
m[, hypoxia_call := fifelse(evidence %in% c("未测及", "两套相反"), "无法判定",
                    fifelse(!is.na(Z_hyp) & abs(Z_hyp) >= 1.96, ifelse(Z_hyp > 0, "低氧上调", "低氧下调"),
                    fifelse(!is.na(Z_hyp) & abs(Z_hyp) >= 1.28, "探索性（未达名义0.05）", "低氧不变")))]
say("低氧判定分布："); print(m[, .N, by = hypoxia_call][order(-N)])
say("证据强度：");     print(m[, .N, by = evidence][order(-N)])

m[, disease_deg := !is.na(adjP_pah) & adjP_pah < 0.05 & abs(logFC_pah) > 0.585]
m[, disease_p   := !is.na(adjP_pah) & adjP_pah < 0.05]
say("疾病端：adjP<0.05 者 ", sum(m$disease_p), "；其中同时 |logFC|>0.585 者 ", sum(m$disease_deg))

m[, three_way_measured := hypoxia_call %in% c("低氧上调","低氧下调") & disease_deg]
m[, three_way_curated  := in_hallmark & hypoxia_call %in% c("低氧上调","低氧下调") & disease_deg]
say("三层交集（实测低氧 ∩ 靶点 ∩ DEG）：", sum(m$three_way_measured))
say("三层交集（Hallmark ∩ 靶点 ∩ DEG，仍需实测方向）：", sum(m$three_way_curated))

cat("\n=== 三层交集（实测）===\n")
if (sum(m$three_way_measured)) {
  print(m[three_way_measured == TRUE, .(gene, compounds, best_nM, median_nM, n_valid, Z_hyp,
                                        logFC_159668, logFC_8078, logFC_pah, adjP_pah, module)][order(-abs(Z_hyp))])
} else cat("（空）\n")

cat("\n=== 主集（<=1000 nM）靶点全景 ===\n")
print(m[best_nM <= 1000][order(best_nM), .(gene, best_nM, median_nM, n_valid, compounds,
                                           evidence, Z_hyp, P_hyp, hypoxia_call,
                                           logFC_pah, adjP_pah, in_hallmark, module)])

cat("\n=== CA / PTGS / PTGDS 专项 ===\n")
KEY <- c("CA1","CA2","CA3","CA4","CA5A","CA5B","CA6","CA7","CA9","CA12","CA13","CA14",
         "PTGS1","PTGS2","PTGES","PTGIS","PTGDS","MAPK14","PDE5A")
print(m[gene %in% KEY][order(best_nM), .(gene, best_nM, median_nM, n_valid, compounds, evidence,
                                         Z_hyp, P_hyp, hypoxia_call, logFC_pah, adjP_pah,
                                         in_hallmark, module)])

fwrite(m[order(hypoxia_call, -abs(Z_hyp))], file.path(RES, "target_availability.tsv"), sep = "\t")
fwrite(m[gene %in% KEY][order(best_nM)], file.path(RES, "target_key_panel.tsv"), sep = "\t")

issue("靶点可及性", sprintf(paste0("修复 standard_relation 与 data_validity 过滤后，人源单蛋白靶点 %d 个基因（主集 ≤1000 nM 者 %d 个）；",
      "低氧判定：%s；疾病端 adjP<0.05 且 |logFC|>0.585 者 %d 个；三层交集 %d 个"),
      nrow(m), per[best_nM <= 1000, .N],
      paste(m[, .N, by = hypoxia_call][order(-N)]$hypoxia_call, m[, .N, by = hypoxia_call][order(-N)]$N, sep = "=", collapse = "，"),
      sum(m$disease_deg), sum(m$three_way_measured)))
say("完成")
