#!/usr/bin/env Rscript
# 04_summarize.R : combine per-group stats + enrichment summary into ko_summary.tsv
suppressPackageStartupMessages({library(data.table)})
W <- "/home/user/haph_nettox/scTenifoldKnk_20261225"
RES <- file.path(W, "res")
GRP_ORDER <- c("CA2_Epithelial","CA4_Endo1","CA4_DonorEndo1","PTGS2_Granulocytes","PTGDS_Fibro","CA12_Epithelial")
st <- rbindlist(lapply(GRP_ORDER, function(g) fread(file.path(RES, "stats", paste0(g, "_stats.tsv")))))
en <- fread(file.path(RES, "enrichment", "enrichment_summary.tsv"))
d <- merge(st, en[, .(group, enrichment_rule, n_fg, n_bg,
                      go_terms_out, go_fdr_lt_05, top_go_term, top_go_padj,
                      kegg_terms_out, kegg_fdr_lt_05, top_kegg_term, top_kegg_padj,
                      hallmark_terms_out, hallmark_fdr_lt_05, top_hallmark_term, top_hallmark_padj)],
           by = "group", all.x = TRUE, sort = FALSE)
d <- d[match(GRP_ORDER, group)]
setcolorder(d, c("group","celltype","disease_filter","ko_gene","n_cells","ko_positive_cells","ko_detection_pct",
                 "gene_filter_pct","n_genes_input","n_genes_network","grn_edges","grn_density","ko_out_edges",
                 "n_p_lt_05","n_fdr_lt_05","n_perturbed_excl_ko_p","n_perturbed_excl_ko_fdr",
                 "ko_self_Z","ko_self_padj","runtime_sec","top10_perturbed_genes_by_Z",
                 "enrichment_rule","n_fg","n_bg",
                 "go_terms_out","go_fdr_lt_05","top_go_term","top_go_padj",
                 "kegg_terms_out","kegg_fdr_lt_05","top_kegg_term","top_kegg_padj",
                 "hallmark_terms_out","hallmark_fdr_lt_05","top_hallmark_term","top_hallmark_padj"))
fwrite(d, file.path(RES, "ko_summary.tsv"), sep = "\t")
print(d[, .(group, n_cells, ko_positive_cells, ko_detection_pct, n_genes_input,
            n_p_lt_05, n_fdr_lt_05, n_perturbed_excl_ko_fdr, runtime_sec, enrichment_rule, n_fg)])
cat("wrote res/ko_summary.tsv:", nrow(d), "rows x", ncol(d), "cols\n")
