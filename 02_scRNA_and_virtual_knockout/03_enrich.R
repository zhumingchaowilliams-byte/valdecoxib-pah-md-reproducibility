#!/usr/bin/env Rscript
# 03_enrich.R : GO BP / KEGG / Hallmark enrichment on significant perturbed genes (renv env)
suppressPackageStartupMessages({
  library(data.table); library(clusterProfiler); library(org.Hs.eg.db)
})
W <- "/home/user/haph_nettox/scTenifoldKnk_20261225"
RES <- file.path(W, "res")
dir.create(file.path(RES, "enrichment"), recursive = TRUE, showWarnings = FALSE)
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", sep = "")

GRP_ORDER <- c("CA2_Epithelial","CA4_Endo1","CA4_DonorEndo1","PTGS2_Granulocytes","PTGDS_Fibro","CA12_Epithelial")
KO <- c(CA2_Epithelial="CA2", CA4_Endo1="CA4", CA4_DonorEndo1="CA4",
        PTGS2_Granulocytes="PTGS2", PTGDS_Fibro="PTGDS", CA12_Epithelial="CA12")

## ---- KEGG local reference from rest.kegg.jp ----
refdir <- file.path(W, "ref"); dir.create(refdir, showWarnings = FALSE)
kl <- file.path(refdir, "kegg_link_hsa_pathway.tsv")
kp <- file.path(refdir, "kegg_list_pathway_hsa.tsv")
if (!file.exists(kl)) download.file("https://rest.kegg.jp/link/hsa/pathway", kl, quiet = TRUE, method = "libcurl")
if (!file.exists(kp)) download.file("https://rest.kegg.jp/list/pathway/hsa", kp, quiet = TRUE, method = "libcurl")
link <- fread(kl, header = FALSE, col.names = c("pathway", "gene"))
link[, pathway := sub("^path:hsa", "hsa", pathway)]
link[, gene := sub("^hsa:", "", gene)]
kmap <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = unique(link$gene),
                                               columns = "SYMBOL", keytype = "ENTREZID"))
setDT(kmap)
k2g <- merge(link, kmap, by.x = "gene", by.y = "ENTREZID")[!is.na(SYMBOL)]
kegg_t2g <- unique(k2g[, .(term = pathway, gene = SYMBOL)])
kpath <- fread(kp, header = FALSE)
kpath[, description := sub(" - Homo sapiens \\(human\\)$", "", V2)]
kegg_t2n <- kpath[, .(term = V1, name = description)]
say("KEGG terms=", uniqueN(kegg_t2g$term), " pairs=", nrow(kegg_t2g))

## ---- Hallmark local GMT ----
gmt_file <- "/home/user/haph_nettox/data/raw/h.all.v2023.2.Hs.symbols.gmt"
lines <- readLines(gmt_file)
hl <- lapply(lines, function(x) {
  p <- strsplit(x, "\t", fixed = TRUE)[[1]]
  data.table(term = p[1], gene = p[-c(1, 2)])
})
hall_t2g <- unique(rbindlist(hl))
hall_t2n <- data.table(term = unique(hall_t2g$term), name = unique(hall_t2g$term))
say("Hallmark terms=", uniqueN(hall_t2g$term), " pairs=", nrow(hall_t2g))

write_out <- function(obj, path) {
  if (is.null(obj)) return(list(n = 0L, n_sig = 0L, top = NA_character_, top_padj = NA_real_))
  dt <- tryCatch(as.data.table(as.data.frame(obj)), error = function(e) data.table())
  if (nrow(dt) == 0) {
    fwrite(dt, path, sep = "\t")
    return(list(n = 0L, n_sig = 0L, top = NA_character_, top_padj = NA_real_))
  }
  if ("pvalue" %in% names(dt)) setorder(dt, pvalue)
  n_all <- nrow(dt)
  n_sig_all <- sum(dt$p.adjust < 0.05, na.rm = TRUE)
  sel <- dt[pvalue < 0.05]
  if (nrow(sel) == 0) sel <- head(dt, 20)
  fwrite(sel, path, sep = "\t")
  list(n = nrow(sel), n_all = n_all, n_sig = n_sig_all,
       top = dt$Description[1], top_padj = dt$p.adjust[1])
}

summ <- list()
for (grp in GRP_ORDER) {
  ko <- KO[[grp]]
  dr <- fread(file.path(RES, "diffRegulation", paste0(grp, "_diffRegulation.tsv")))
  genes_in <- fread(file.path(W, "inputs", paste0(grp, "_genes.txt")), header = FALSE)$V1
  dr <- dr[gene != ko]
  bg <- setdiff(genes_in, ko)
  n_fdr <- sum(dr$p.adj < 0.05, na.rm = TRUE)
  n_p <- sum(dr$p.value < 0.05, na.rm = TRUE)
  if (n_fdr >= 20) {
    rule <- "FDR<0.05"; fg <- dr[p.adj < 0.05, gene]
  } else if (n_p >= 20) {
    rule <- "p<0.05"; fg <- dr[p.value < 0.05, gene]
  } else {
    rule <- "Top50_by_Z"; fg <- head(dr[order(-Z), gene], 50)
  }
  fg <- unique(intersect(fg, bg))
  say(sprintf("%s: rule=%s, n_fg=%d (FDR<0.05=%d, p<0.05=%d), bg=%d", grp, rule, length(fg), n_fdr, n_p, length(bg)))

  ego <- tryCatch(enrichGO(gene = fg, universe = bg, OrgDb = org.Hs.eg.db, keyType = "SYMBOL",
                           ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1,
                           minGSSize = 10, maxGSSize = 500, readable = TRUE),
                  error = function(e) { say("GO ERR: ", conditionMessage(e)); NULL })
  ekegg <- tryCatch(enricher(gene = fg, universe = bg, TERM2GENE = as.data.frame(kegg_t2g),
                             TERM2NAME = as.data.frame(kegg_t2n), pvalueCutoff = 1, qvalueCutoff = 1,
                             minGSSize = 5, maxGSSize = 500),
                    error = function(e) { say("KEGG ERR: ", conditionMessage(e)); NULL })
  ehall <- tryCatch(enricher(gene = fg, universe = bg, TERM2GENE = as.data.frame(hall_t2g),
                             TERM2NAME = as.data.frame(hall_t2n), pvalueCutoff = 1, qvalueCutoff = 1,
                             minGSSize = 10, maxGSSize = 500),
                    error = function(e) { say("HALL ERR: ", conditionMessage(e)); NULL })

  g <- write_out(ego, file.path(RES, "enrichment", paste0(grp, "_go_bp.tsv")))
  k <- write_out(ekegg, file.path(RES, "enrichment", paste0(grp, "_kegg.tsv")))
  h <- write_out(ehall, file.path(RES, "enrichment", paste0(grp, "_hallmark.tsv")))
  summ[[grp]] <- data.table(
    group = grp, enrichment_rule = rule, n_fg = length(fg), n_bg = length(bg),
    go_terms_out = g$n, go_fdr_lt_05 = g$n_sig, top_go_term = g$top, top_go_padj = g$top_padj,
    kegg_terms_out = k$n, kegg_fdr_lt_05 = k$n_sig, top_kegg_term = k$top, top_kegg_padj = k$top_padj,
    hallmark_terms_out = h$n, hallmark_fdr_lt_05 = h$n_sig, top_hallmark_term = h$top, top_hallmark_padj = h$top_padj
  )
  say(sprintf("  GO out=%d (FDR sig %d) | KEGG out=%d (FDR sig %d) | HALL out=%d (FDR sig %d)",
              g$n, g$n_sig, k$n, k$n_sig, h$n, h$n_sig))
}
enr <- rbindlist(summ)
fwrite(enr, file.path(RES, "enrichment", "enrichment_summary.tsv"), sep = "\t")
print(enr[, .(group, enrichment_rule, n_fg, go_terms_out, top_go_term, top_go_padj,
              top_kegg_term, top_kegg_padj, top_hallmark_term, top_hallmark_padj)])
