#!/usr/bin/env Rscript
# 02_run_ko.R <group>
# scTenifoldKnk single-cell virtual knockout for one target group.
# Input matrix: raw counts (genes x cells), detection filter + top-2000 variable genes
# + forced gKO & core pathway genes; qc = FALSE (external QC/filtering done here).
suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(scTenifoldKnk)
})
BASE <- "/home/user/haph_nettox"
SC   <- file.path(BASE, "data/sc_human/Human_PA_Integrated")
RAW  <- file.path(BASE, "data/raw")
W    <- file.path(BASE, "scTenifoldKnk_20261225")
RES  <- file.path(W, "res")
dir.create(file.path(RES, "diffRegulation"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(RES, "stats"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(W, "inputs"), recursive = TRUE, showWarnings = FALSE)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: 02_run_ko.R <group>")
grp <- args[1]
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", sep = "")
say("GROUP: ", grp)

GROUPS <- list(
  CA2_Epithelial      = list(ct = "Epithelial",   dz = NULL,    n = NULL, ko = "CA2"),
  CA4_Endo1           = list(ct = "Endo 1",       dz = NULL,    n = NULL, ko = "CA4"),
  CA4_DonorEndo1      = list(ct = "Endo 1",       dz = "Donor", n = NULL, ko = "CA4"),
  PTGS2_Granulocytes  = list(ct = "Granulocytes", dz = NULL,    n = NULL, ko = "PTGS2"),
  PTGDS_Fibro         = list(ct = "Fibro",        dz = NULL,    n = 1500, ko = "PTGDS"),
  CA12_Epithelial     = list(ct = "Epithelial",   dz = NULL,    n = NULL, ko = "CA12")
)
if (!grp %in% names(GROUPS)) stop("unknown group: ", grp)
g <- GROUPS[[grp]]

CORE <- unique(c(
  # CA family
  "CA1","CA2","CA3","CA4","CA5A","CA5B","CA6","CA7","CA8","CA9","CA10","CA11","CA12","CA13","CA14",
  # PTGS / prostanoid (PG) family
  "PTGS1","PTGS2","PTGES","PTGES2","PTGES3","PTGIS","PTGDS","PTGFR","PTGIR","TBXA2R","TBXAS1","HPGDS","AKR1C3",
  "PLA2G4A","PPARG","PDE5A","MAPK14","ADRA1A","ADRA1B","HMOX1","EDN1","VEGFA","NOS3",
  # hypoxia axis
  "HIF1A","EPAS1","HIF1AN","ARNT","EGLN1","EGLN2","EGLN3","VHL","SLC2A1","LDHA","PDK1","PGK1",
  "ENO1","HK2","BNIP3","ANGPTL4","SERPINE1","ADM","NDRG1",
  # PAH vascular-remodelling / genetic markers
  "BMPR2","KCNK3","ACVRL1","ENG","SMAD9","CAV1","NOTCH3","SOX17","EIF2AK4","KDR","FLT1","PTPN11",
  "KLF2","KLF4","BMP4","BMPR1A","TGFBR2","SLC7A5","TTC8"
))

## ---- data load (same logic as 13_scRNA_pseudobulk.R) ----
md <- fread(file.path(RAW, "GSE210248_Human_PA_Metadata.csv.gz"), sep = ";", header = TRUE)
setnames(md, 1, "barcode")
ft <- fread(file.path(SC, "features.tsv.gz"), header = FALSE)
bc <- fread(file.path(SC, "barcodes.tsv.gz"), header = FALSE)
X <- readMM(file.path(SC, "matrix.mtx.gz"))
X <- as(X, "CsparseMatrix")
rownames(X) <- make.unique(ft$V2); colnames(X) <- bc$V1
mi <- match(colnames(X), md$barcode)
okc <- !is.na(mi); X <- X[, okc]; mi <- mi[okc]
ct <- md$Cell_annotation[mi]; dz <- md$disease[mi]
if (anyDuplicated(ft$V2)) {
  gf <- factor(ft$V2)
  P <- sparse.model.matrix(~0 + gf)
  X <- t(P) %*% X
  rownames(X) <- levels(gf)
}
say("matrix loaded: ", nrow(X), " genes x ", ncol(X), " cells")

## ---- cell group ----
idx <- which(ct == g$ct & (if (is.null(g$dz)) TRUE else dz == g$dz))
if (!is.null(g$n) && length(idx) > g$n) {
  set.seed(42)
  idx <- sort(sample(idx, g$n))
  say("downsampled to ", length(idx), " cells with set.seed(42)")
}
ncell <- length(idx); cell_bc <- colnames(X)[idx]
ko <- g$ko
stopifnot(ko %in% rownames(X))
ko_pos <- sum(X[ko, idx] > 0)
say(sprintf("cells=%d, %s positive=%d (%.2f%%)", ncell, ko, ko_pos, 100*ko_pos/ncell))

## ---- input gene selection ----
# use counts>0 detection within group; transient copy for row stats
Mraw <- X[, idx, drop = FALSE]
det <- Matrix::rowMeans(Mraw > 0)
pct_thr <- 0.05
cand <- which(det >= pct_thr)
if (length(cand) < 2000) { pct_thr <- 0.03; cand <- which(det >= pct_thr) }
lib <- Matrix::colSums(Mraw)
nrm <- Mraw %*% Diagonal(x = 1e4 / pmax(lib, 1))
nrm@x <- log1p(nrm@x)
m1 <- Matrix::rowMeans(nrm)
nrm2 <- nrm; nrm2@x <- nrm2@x^2
m2 <- Matrix::rowMeans(nrm2)
v <- pmax(m2 - m1^2, 0)
ord <- order(-v[cand], -m1[cand])
top <- cand[ord][seq_len(min(2000, length(cand)))]
top <- rownames(X)[top]

core_in <- intersect(CORE, rownames(X))
core_not_top <- setdiff(core_in, top)
genes <- unique(c(top, ko, core_not_top))
say(sprintf("genes: %d (top2000=%d, pct_thr=%.0f%%, candidates=%d, forced core=%d [%d outside top], n_total=%d)",
            length(genes), length(top), 100*pct_thr, length(cand), length(core_not_top),
            length(core_not_top), length(genes)))
core_det <- det[core_not_top]
say("forced core genes with zero detection in this group: ", sum(core_det == 0),
    if (sum(core_det == 0) > 0) paste0(" (", paste(names(core_det)[core_det == 0], collapse = ","), ")") else "")

M <- Mraw[genes, , drop = FALSE]
M <- as(M, "dgCMatrix")
## save inputs for reproducibility
fwrite(data.table(gene = genes), file.path(W, "inputs", paste0(grp, "_genes.txt")), sep = "\t", col.names = FALSE)
fwrite(data.table(barcode = cell_bc), file.path(W, "inputs", paste0(grp, "_cells.txt")), sep = "\t", col.names = FALSE)

## ---- scTenifoldKnk ----
nc_nCells <- min(500, floor(0.8 * ncell))
say(sprintf("scTenifoldKnk: qc=FALSE, nc_nNet=10, nc_nCells=%d, nc_nComp=3, nc_q=0.90, td_K=3, nCores=16, seed=42", nc_nCells))
t0 <- Sys.time()
set.seed(42)
out <- scTenifoldKnk::scTenifoldKnk(
  countMatrix = M,
  gKO = ko,
  transcriptomeWide = FALSE,
  qc = FALSE,
  nc_nNet = 10,
  nc_nCells = nc_nCells,
  nc_nComp = 3,
  nc_q = 0.90,
  td_K = 3,
  nCores = 16,
  seed = 42,
  dr_direction = TRUE
)
runtime <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
say(sprintf("done in %.1f s", runtime))

DR <- as.data.table(out$diffRegulation)
WT <- out$tensorNetworks$WT
ko_out <- sum(WT[ko, ] != 0)
n_edges <- Matrix::nnzero(WT)
n_net_genes <- nrow(WT)

## full table (not truncated)
fwrite(DR, file.path(RES, "diffRegulation", paste0(grp, "_diffRegulation.tsv")), sep = "\t")

## stats row
d_ko <- DR[gene == ko]
d_other <- DR[gene != ko]
setorder(d_other, -Z)
top10 <- head(d_other, 10)
top10_str <- paste0(top10$gene, "(", sprintf("%.2f", top10$Z), ")", collapse = ",")
stats <- data.table(
  group = grp, celltype = g$ct, disease_filter = ifelse(is.null(g$dz), "all", g$dz),
  ko_gene = ko, n_cells = ncell, ko_positive_cells = ko_pos,
  ko_detection_pct = round(100 * ko_pos / ncell, 2),
  gene_filter_pct = pct_thr * 100, n_genes_input = length(genes),
  n_genes_network = n_net_genes, grn_edges = n_edges,
  grn_density = round(n_edges / (n_net_genes * (n_net_genes - 1)), 6),
  ko_out_edges = ko_out,
  ko_self_Z = if (nrow(d_ko)) round(d_ko$Z[1], 3) else NA_real_,
  ko_self_padj = if (nrow(d_ko)) signif(d_ko$p.adj[1], 3) else NA_real_,
  n_p_lt_05 = sum(DR$p.value < 0.05, na.rm = TRUE),
  n_fdr_lt_05 = sum(DR$p.adj < 0.05, na.rm = TRUE),
  n_perturbed_excl_ko_fdr = sum(d_other$p.adj < 0.05, na.rm = TRUE),
  n_perturbed_excl_ko_p = sum(d_other$p.value < 0.05, na.rm = TRUE),
  runtime_sec = round(runtime, 1),
  top10_perturbed_genes_by_Z = top10_str
)
fwrite(stats, file.path(RES, "stats", paste0(grp, "_stats.tsv")), sep = "\t")
say("saved: ", nrow(DR), " rows; FDR<0.05=", stats$n_fdr_lt_05, "; p<0.05=", stats$n_p_lt_05,
    "; ko_out_edges=", ko_out)
print(head(DR[order(p.value)], 8))
