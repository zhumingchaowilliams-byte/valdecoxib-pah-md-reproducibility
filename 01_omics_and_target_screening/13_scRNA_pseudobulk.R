#!/usr/bin/env Rscript
# 13_scRNA_pseudobulk.R (v2, 2026-12-07)
# GSE210248 人肺动脉单细胞：靶点的细胞类型定位与病组内差异
# v2 变更：①靶点列表动态读取 01 重跑后的亚微摩尔主集，并并入机制锚点与全部 CA 家族
#            （旧版一个 CA 都未列，与"主集靶点全部进入单细胞定位"的要求不符）；
#          ②pseudobulk 前增加 样本×细胞类型 >=20 细胞过滤，避免个别样本的少数细胞独占权重；
#          ③归一化改用 edgeR TMM（旧版裸 CPM 在 pseudobulk 深度差异大时偏差明显）。
suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(limma); library(edgeR)
})
BASE <- Sys.getenv("HAPH_BASE", "/home/user/haph_nettox")
SC <- file.path(BASE, "data/sc_human/Human_PA_Integrated"); RAW <- file.path(BASE, "data/raw")
RES <- file.path(BASE, "results"); GS <- file.path(BASE, "genesets"); LOG <- file.path(BASE, "logs/ISSUES.md")
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", sep = "")
issue <- function(tag, msg) cat(sprintf("- **%s** %s: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M"), tag, msg),
                                 file = LOG, append = TRUE)

## ---- 元数据 ----
md <- fread(file.path(RAW, "GSE210248_Human_PA_Metadata.csv.gz"), sep = ";", header = TRUE)
setnames(md, 1, "barcode")
say("元数据 ", nrow(md), " 行 × ", ncol(md), " 列")
keep_cols <- c("barcode","orig.ident","disease","Cell_annotation","Compartments","new.ident")
md <- md[, ..keep_cols]
say("样本×病组："); print(unique(md[, .(new.ident, orig.ident, disease)]))
say("细胞类型："); print(md[, .N, by = Cell_annotation][order(-N)])

## ---- 矩阵 ----
ft <- fread(file.path(SC, "features.tsv.gz"), header = FALSE)
bc <- fread(file.path(SC, "barcodes.tsv.gz"), header = FALSE)
say("features ", nrow(ft), "；barcodes ", nrow(bc))
X <- readMM(file.path(SC, "matrix.mtx.gz"))
X <- as(X, "CsparseMatrix")
say("矩阵 ", nrow(X), " × ", ncol(X), "，非零 ", length(X@x))
stopifnot(nrow(X) == nrow(ft), ncol(X) == nrow(bc))
rownames(X) <- make.unique(ft$V2); colnames(X) <- bc$V1

## 按 barcode 对齐元数据
mi <- match(colnames(X), md$barcode)
say("元数据匹配率 ", sprintf("%.3f (%d/%d)", mean(!is.na(mi)), sum(!is.na(mi)), ncol(X)))
okc <- !is.na(mi)
X <- X[, okc]; mi <- mi[okc]
ct <- md$Cell_annotation[mi]; dz <- md$disease[mi]; sm <- md$new.ident[mi]
say("保留细胞 ", ncol(X), "；PAH ", sum(dz == "PAH"), "，Donor ", sum(dz == "Donor"))

## 重复符号合并（按行求和，保持 基因×细胞 方向）
if (anyDuplicated(ft$V2)) {
  g <- factor(ft$V2)
  P <- sparse.model.matrix(~0 + g)          # 探针 × 基因
  X <- t(P) %*% X                           # 基因 × 细胞
  rownames(X) <- levels(g)
  say("合并重复符号后基因数 ", nrow(X))
} else {
  rownames(X) <- ft$V2
}
stopifnot(ncol(X) == length(ct))

## ---- 细胞类型 × 病组 计数 ----
tb <- data.table(celltype = ct, disease = dz, sample = sm)
cnt <- tb[, .N, by = .(celltype, disease, sample)]
fwrite(cnt, file.path(RES, "sc_celltype_counts.tsv"), sep = "\t")
say("细胞类型×病组 汇总："); print(dcast(cnt[, .(N = sum(N)), by = .(celltype, disease)], celltype ~ disease, value.var = "N"))

## ---- 归一化（仅用于描述性定位）----
lib <- Matrix::colSums(X)
Xn <- X %*% Diagonal(x = 1e4 / pmax(lib, 1))
Xn@x <- log1p(Xn@x)

## ---- 目标基因：主集动态纳入 ----
prim <- fread(file.path(GS, "targets_primary_genes.tsv"))
TG_primary <- prim$gene
TG_mech <- c("PTGS1","PTGS2","PTGES","PTGES2","PTGIS","PTGDS","PTGFR","TBXA2R","TBXAS1","HPGDS",
             "PLA2G4A","PPARG","PDE5A","MAPK14","ADRA1A","ADRA1B","HMOX1","EDN1","VEGFA","NOS3","HIF1A","LDHA","CAV1")
TG_ca <- c("CA1","CA2","CA3","CA4","CA5A","CA5B","CA6","CA7","CA9","CA12","CA13","CA14")
TG_all <- unique(c(TG_primary, TG_mech, TG_ca))
TG <- intersect(TG_all, rownames(Xn))
miss_prim <- setdiff(TG_primary, rownames(Xn))
say("主集 ", length(TG_primary), " 个：", paste(TG_primary, collapse = ","))
say("并入机制锚点与 CA 家族后共 ", length(TG_all), " 个，矩阵内可查 ", length(TG), " 个")
say("主集缺失（矩阵无该符号）：", if (length(miss_prim)) paste(miss_prim, collapse = ",") else "无")
MK <- c("MYH11","ACTA2","TAGLN","CNN1","PECAM1","CLDN5","VWF","COL1A1","DCN","LUM",
        "CD68","CD14","PTPRC","CD3E","MS4A1","NKG7","TPSAB1","HBB")
MK <- intersect(MK, rownames(Xn))
say("标志基因 ", length(MK), "：", paste(MK, collapse = ","))

genes <- unique(c(TG, MK))
sub <- Xn[genes, , drop = FALSE]
rc <- function(M) Matrix::rowSums(M) / ncol(M)
res <- rbindlist(lapply(sort(unique(ct)), function(k) {
  idx <- which(ct == k)
  if (length(idx) < 20) return(NULL)
  M <- sub[, idx, drop = FALSE]
  data.table(celltype = k,
             gene = genes,
             mean_expr = as.numeric(rc(M)),
             pct_expr = as.numeric(rc(M > 0)) * 100,
             n_cell = length(idx),
             pct_PAH = as.numeric(rc(M[, dz[idx] == "PAH", drop = FALSE] > 0)) * 100,
             pct_Donor = as.numeric(rc(M[, dz[idx] == "Donor", drop = FALSE] > 0)) * 100)
}))
fwrite(res, file.path(RES, "sc_gene_by_celltype.tsv"), sep = "\t")

## ---- pseudobulk：样本 × 细胞类型，>=20 细胞 ----
grp <- paste(sm, ct, sep = "|")
ncell <- data.table(grp = grp)[, .N, by = grp]
setorder(ncell, -N)
keepg <- ncell[N >= 20]$grp
say("样本×细胞类型 共 ", nrow(ncell), " 组；<20 细胞剔除 ", sum(ncell$N < 20),
    " 组，保留 ", length(keepg), " 组")
selc <- grp %in% keepg
P <- sparse.model.matrix(~0 + factor(grp[selc]))
colnames(P) <- levels(factor(grp[selc]))
pb <- as.matrix(X[, selc] %*% P)
say("pseudobulk 矩阵 ", nrow(pb), " 基因 × ", ncol(pb), " 组")

meta <- data.table(grp = colnames(P))
meta[, sample := sub("\\|.*", "", grp)]
meta[, celltype := sub(".*\\|", "", grp)]
meta[, n_cell := ncell$N[match(grp, ncell$grp)]]
ds <- unique(md[, .(new.ident, disease)])
meta <- merge(meta, ds, by.x = "sample", by.y = "new.ident", all.x = TRUE)
say("pseudobulk 组："); print(meta[, .(n = .N), by = .(celltype, disease)])

## TMM 归一化
dge <- DGEList(counts = pb)
dge <- calcNormFactors(dge, method = "TMM")
lg <- cpm(dge, log = TRUE, prior.count = 1)
say("TMM 因子范围 ", sprintf("%.3f 至 %.3f", min(dge$samples$norm.factors), max(dge$samples$norm.factors)))

use <- meta[, .(nPAH = sum(disease == "PAH", na.rm = TRUE),
                nDonor = sum(disease == "Donor", na.rm = TRUE)), by = celltype]
use <- use[nPAH >= 3 & nDonor >= 3]
say("可做组间比较的细胞类型：", paste(use$celltype, collapse = ", "))

out <- rbindlist(lapply(use$celltype, function(k) {
  sel <- which(meta$celltype == k)
  E <- lg[, sel, drop = FALSE]
  E <- E[rowSums(E > 1) >= 3, , drop = FALSE]
  d <- factor(meta$disease[sel], levels = c("Donor", "PAH"))
  design <- model.matrix(~0 + d); colnames(design) <- c("Donor", "PAH")
  fit <- eBayes(contrasts.fit(lmFit(E, design),
               makeContrasts(PAHvsDonor = PAH - Donor, levels = design)), trend = TRUE)
  tt <- topTable(fit, coef = "PAHvsDonor", number = Inf, sort.by = "t")
  tt$gene <- rownames(tt); tt$celltype <- k
  as.data.table(tt)
}))
out[, in_primary := gene %in% TG_primary]
fwrite(out, file.path(RES, "sc_pseudobulk_de.tsv"), sep = "\t")

say("=== 各细胞类型内 PAH vs Donor 的靶点 logFC ===")
tt <- out[gene %in% TG]
print(dcast(tt[celltype %in% use$celltype], gene ~ celltype, value.var = "logFC")[order(gene)])
say("目标基因中 FDR<0.05 的条目：", nrow(tt[adj.P.Val < 0.05]))
if (nrow(tt[adj.P.Val < 0.05])) print(tt[adj.P.Val < 0.05][order(adj.P.Val), .(celltype, gene, logFC, adj.P.Val)])
say("=== 各细胞类型 FDR<0.05 基因数 ===")
print(out[, .(sig = sum(adj.P.Val < 0.05), n = .N), by = celltype][order(-sig)])

## ---- CA / PTGS / PTGDS 专项面板 ----
KEY <- intersect(unique(c(TG_ca, "PTGS1","PTGS2","PTGES","PTGES2","PTGIS","PTGDS","PTGFR","TBXA2R","TBXAS1")), TG)
det <- dcast(res[gene %in% KEY], gene ~ celltype, value.var = "pct_expr")
setnames(det, -1, paste0(names(det)[-1], "_pct"))
lf <- dcast(tt[gene %in% KEY & celltype %in% use$celltype], gene ~ celltype, value.var = "logFC")
setnames(lf, -1, paste0(names(lf)[-1], "_logFC"))
ap <- dcast(tt[gene %in% KEY & celltype %in% use$celltype], gene ~ celltype, value.var = "adj.P.Val")
setnames(ap, -1, paste0(names(ap)[-1], "_adjP"))
kp <- Reduce(function(a, b) merge(a, b, by = "gene", all = TRUE), list(det, lf, ap))
kp <- merge(kp, prim[, .(gene, best_nM, median_nM, n_valid, compounds)], by = "gene", all.x = TRUE)
setorder(kp, best_nM)
fwrite(kp, file.path(RES, "sc_key_panel.tsv"), sep = "\t")
cat("\n=== CA / PTGS / PTGDS 单细胞定位 ===\n")
print(kp[order(best_nM), .(gene, best_nM, n_valid, compounds)])

issue("单细胞", sprintf(paste0("GSE210248 人肺动脉 scRNA，%d 细胞（PAH %d、Donor %d），6 例样本（3v3），作者元数据提供细胞类型标注。",
      "靶点集改为动态读取主集（%d 个，矩阵内可查 %d 个）并并入机制锚点与 CA 家族，合计 %d 个；",
      "pseudobulk 按 样本×细胞类型 聚合，剔除 <20 细胞的组（%d 组），edgeR TMM 归一化；可比较细胞类型 %d 种"),
      ncol(X), sum(dz == "PAH"), sum(dz == "Donor"),
      length(TG_primary), length(intersect(TG_primary, TG)), length(TG), sum(ncell$N < 20), nrow(use)))
say("完成")
