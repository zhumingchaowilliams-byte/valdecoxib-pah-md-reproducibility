# ==============================================================================
# Fig 7 — Single-Cell Virtual Knockout Analysis (scTenifoldKnk 2.0.0, GSE210248)
# Authentic JAR (2026) R/ggplot2 style with honest separation of biological
# compartment-specific signals from ubiquitous ribosomal (RPL/RPS) hubs:
#   A. FDR<0.05 perturbed genes stacked bar (non-ribosomal vs RPL/RPS hubs)
#   B. CA4 endothelial sensitivity concordance (All Endo 1 vs Donor Endo 1)
#   C. 4-facet Top 10 non-ribosomal perturbed gene lollipops (CA2, CA12, CA4, PTGS2)
#   D. Compartment-specific biological enrichment bubble plot (excl. KEGG artifact)
#   E. PTGDS fibroblast Top 10 non-ribosomal perturbed genes (links to GeoMx ADV)
# ==============================================================================
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggrepel)
  library(patchwork)
  library(stringr)
})

BASE <- "E:/A案_低氧肺血管_方法数据包_20261225"
VKO  <- file.path(BASE, "02_结果数据/06_scTenifoldKnk_虚拟敲除/A案_scTenifoldKnk_补齐包")
OUT  <- file.path(BASE, "figures_JAR_v3")

COL_RED  <- "#B83B33"
COL_BLUE <- "#54789C"
COL_OCH  <- "#CE8A39"
COL_TEAL <- "#5B9B96"
COL_RIBO <- "#A9BCCB"

theme_jar_bw <- function(base_size = 8.4) {
  theme_bw(base_size = base_size, base_family = "sans") +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(color = "#111111", fill = NA, linewidth = 0.62),
      strip.background = element_rect(fill = "#F4F4F4", color = "#111111", linewidth = 0.58),
      strip.text = element_text(size = base_size - 0.1, face = "bold", color = "#111111"),
      axis.text = element_text(color = "#111111", size = base_size - 0.8),
      axis.title = element_text(color = "#111111", size = base_size - 0.1),
      axis.ticks = element_line(color = "#111111", linewidth = 0.45),
      plot.title = element_text(color = "#111111", size = base_size + 0.9, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(color = "#444444", size = base_size - 1.2, hjust = 0.5, margin = margin(b = 2)),
      legend.background = element_blank(),
      legend.key = element_blank(),
      plot.margin = margin(5, 7, 5, 6)
    )
}

groups <- c("CA2_Epithelial", "CA12_Epithelial", "CA4_Endo1", "CA4_DonorEndo1", "PTGS2_Granulocytes", "PTGDS_Fibro")
grp_nice <- c(
  CA2_Epithelial     = "CA2 (Epithelial)",
  CA12_Epithelial    = "CA12 (Epithelial, expl.)",
  CA4_Endo1          = "CA4 (Endo 1, all)",
  CA4_DonorEndo1     = "CA4 (Endo 1, Donor)",
  PTGS2_Granulocytes = "PTGS2 (Granulocytes)",
  PTGDS_Fibro        = "PTGDS (Fibroblast)"
)

ko_sum <- read_tsv(file.path(VKO, "ko_summary.tsv"), show_col_types = FALSE)

# Load all 6 diffRegulation tables (excluding gKO itself)
dr_list <- lapply(groups, function(g) {
  ko_gene <- str_split(g, "_")[[1]][1]
  read_tsv(file.path(VKO, "diffRegulation", paste0(g, "_diffRegulation.tsv")), show_col_types = FALSE) %>%
    filter(gene != ko_gene) %>%
    mutate(
      group = g,
      is_ribo = str_detect(gene, "^(RPL|RPS|MRPL|MRPS)"),
      sig_fdr = p.adj < 0.05
    )
})
names(dr_list) <- groups
dr_all <- bind_rows(dr_list)

# ------------------------------------------------------------------------------
# Panel A: Perturbation Summary Stacked Bar (Non-ribosomal vs RPL/RPS hubs)
# ------------------------------------------------------------------------------
sum_cnt <- dr_all %>%
  filter(sig_fdr) %>%
  group_by(group, is_ribo) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(
    kind = ifelse(is_ribo, "Ribosomal (RPL/RPS)", "Non-ribosomal genes"),
    nice = factor(grp_nice[group], levels = rev(unname(grp_nice[groups])))
  )

tot_lbl <- dr_all %>%
  filter(sig_fdr) %>%
  group_by(group) %>%
  summarise(tot = n(), nonr = sum(!is_ribo), .groups = "drop") %>%
  left_join(ko_sum %>% select(group, ko_detection_pct, n_cells), by = "group") %>%
  mutate(
    nice = factor(grp_nice[group], levels = rev(unname(grp_nice[groups]))),
    txt = sprintf("%d (%d bio) · %.1f%% det.", tot, nonr, ko_detection_pct)
  )

pA <- ggplot(sum_cnt, aes(x = n, y = nice, fill = kind)) +
  geom_col(width = 0.62, color = "#222222", linewidth = 0.35) +
  geom_text(data = tot_lbl, aes(x = tot + 1.5, y = nice, label = txt),
            inherit.aes = FALSE, hjust = 0, size = 2.15, fontface = "bold", color = "#111111") +
  scale_fill_manual(values = c("Non-ribosomal genes" = COL_RED, "Ribosomal (RPL/RPS)" = COL_RIBO), name = NULL) +
  scale_x_continuous(limits = c(0, 108), breaks = seq(0, 80, 20), expand = expansion(mult = c(0, 0))) +
  labs(
    title = "scTenifoldKnk Perturbed Genes (FDR < 0.05)",
    subtitle = "Excl. gKO itself · Ribosomal hubs separated from biological targets",
    x = "Number of significantly perturbed genes", y = NULL
  ) +
  theme_classic(base_size = 8.3) +
  theme(
    axis.line = element_line(color = "#111111", linewidth = 0.58),
    axis.text.y = element_text(size = 7.6, face = "bold", color = "#111111"),
    plot.title = element_text(size = 9.2, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 6.7, color = "#444444", hjust = 0.5, margin = margin(b = 2)),
    legend.position = "top",
    legend.margin = margin(-2, 0, -4, 0),
    legend.text = element_text(size = 7.2),
    legend.key.size = unit(9, "pt")
  )

# ------------------------------------------------------------------------------
# Panel B: CA4 Endothelial Sensitivity Concordance (All Endo 1 vs Donor Endo 1)
# ------------------------------------------------------------------------------
c_all <- dr_list[["CA4_Endo1"]] %>% select(gene, Z_all = Z, fdr_all = p.adj, is_ribo)
c_don <- dr_list[["CA4_DonorEndo1"]] %>% select(gene, Z_don = Z, fdr_don = p.adj)
ca4_cmp <- inner_join(c_all, c_don, by = "gene") %>%
  mutate(
    cat = case_when(
      fdr_all < 0.05 & fdr_don < 0.05 & !is_ribo ~ "Both FDR<0.05 (non-ribo)",
      fdr_all < 0.05 & fdr_don < 0.05 &  is_ribo ~ "Both FDR<0.05 (RPL/RPS)",
      fdr_all < 0.05 | fdr_don < 0.05            ~ "Single cohort only",
      TRUE                                       ~ "Not significant"
    ),
    cat = factor(cat, levels = c("Both FDR<0.05 (non-ribo)", "Both FDR<0.05 (RPL/RPS)", "Single cohort only", "Not significant"))
  )

r_pear <- cor(ca4_cmp$Z_all, ca4_cmp$Z_don, method = "pearson")
r_spea <- cor(ca4_cmp$Z_all, ca4_cmp$Z_don, method = "spearman")
lbl_b <- ca4_cmp %>% filter(gene %in% c("MALAT1", "CAVIN2", "BTNL9", "HLA-E", "HLA-A", "TXNIP", "CLU", "AQP1", "TMEM100"))

pB <- ggplot(ca4_cmp, aes(x = Z_all, y = Z_don, color = cat)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#888888", linewidth = 0.45) +
  geom_point(data = filter(ca4_cmp, cat == "Not significant"), size = 0.75, alpha = 0.35) +
  geom_point(data = filter(ca4_cmp, cat != "Not significant"), size = 2.0, alpha = 0.90) +
  geom_text_repel(
    data = lbl_b, aes(label = gene),
    color = "#111111", fontface = "bold.italic", size = 2.25,
    bg.color = "white", bg.r = 0.12,
    box.padding = 0.34, point.padding = 0.22,
    segment.color = "#555555", segment.size = 0.3,
    max.overlaps = 30, seed = 42
  ) +
  scale_color_manual(values = c(
    "Both FDR<0.05 (non-ribo)" = COL_RED,
    "Both FDR<0.05 (RPL/RPS)"  = COL_BLUE,
    "Single cohort only"       = COL_OCH,
    "Not significant"          = "#CFCFCF"
  ), name = NULL) +
  annotate("text", x = -1.65, y = 2.65,
           label = sprintf("Pearson r = %.3f\nSpearman ρ = %.3f\nShared genes = %d",
                           r_pear, r_spea, nrow(ca4_cmp)),
           hjust = 0, vjust = 1, size = 2.2, color = "#222222", fontface = "bold", lineheight = 1.08) +
  labs(
    title = "CA4 KO Sensitivity: All vs Donor Endo 1",
    subtitle = "Replicates endothelial identity perturbation without PAH cells",
    x = "Z-score: CA4_Endo1 (1,107 cells)", y = "Z-score: CA4_DonorEndo1 (863 cells)"
  ) +
  theme_jar_bw(8.2) +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 6.7),
    legend.margin = margin(-2, 0, 0, 0),
    legend.key.size = unit(8, "pt")
  ) +
  guides(color = guide_legend(nrow = 2, override.aes = list(size = 2.4, alpha = 1)))

# ------------------------------------------------------------------------------
# Panel C: 4-Facet Top 10 Non-Ribosomal Perturbed Genes (CA2, CA12, CA4, PTGS2)
# ------------------------------------------------------------------------------
c_groups <- c("CA2_Epithelial", "CA12_Epithelial", "CA4_Endo1", "PTGS2_Granulocytes")
c_titles <- c(
  CA2_Epithelial     = "CA2 KO (Epithelial, 47.8%)",
  CA12_Epithelial    = "CA12 KO (Epithelial, 9.7% expl.)",
  CA4_Endo1          = "CA4 KO (Endo 1, 17.0%)",
  PTGS2_Granulocytes = "PTGS2 KO (Granulocytes, 30.0%)"
)

top_c <- bind_rows(lapply(c_groups, function(g) {
  dr_list[[g]] %>%
    filter(!is_ribo) %>%
    arrange(desc(Z)) %>%
    slice_head(n = 10) %>%
    mutate(
      facet_lbl = factor(c_titles[g], levels = unname(c_titles[c_groups])),
      status = ifelse(sig_fdr, "FDR < 0.05", "Top-Z (FDR ≥ 0.05)"),
      ord_gene = paste0(g, "___", gene)
    )
}))

# Order genes ascending within each facet for clean horizontal lollipop
top_c <- top_c %>%
  arrange(facet_lbl, Z) %>%
  mutate(ord_gene = factor(ord_gene, levels = unique(ord_gene)))

pC <- ggplot(top_c, aes(x = Z, y = ord_gene, color = status)) +
  geom_segment(aes(x = 0, xend = Z, yend = ord_gene), linewidth = 1.25, alpha = 0.85) +
  geom_point(size = 3.2) +
  geom_text(aes(label = sprintf("%.2f", Z)), hjust = -0.35, size = 2.0, color = "#222222", show.legend = FALSE) +
  facet_wrap(~facet_lbl, nrow = 1, scales = "free") +
  scale_y_discrete(labels = function(x) str_remove(x, "^.*___")) +
  scale_color_manual(values = c("FDR < 0.05" = COL_RED, "Top-Z (FDR ≥ 0.05)" = COL_BLUE), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(
    title = "Top 10 Non-Ribosomal Perturbed Genes per Compartment",
    subtitle = "CA2/CA12 converge on surfactant homeostasis (SFTPA1/SFTPC/SFTPA2/NPC2) · CA4 perturbs EC markers · PTGS2 perturbs ATP synthase",
    x = "scTenifoldKnk perturbation Z-score", y = NULL
  ) +
  theme_jar_bw(8.1) +
  theme(
    axis.text.y = element_text(size = 7.2, face = "bold.italic", color = "#111111"),
    legend.position = "top",
    legend.margin = margin(-2, 0, -4, 0),
    legend.text = element_text(size = 7.2)
  )

# ------------------------------------------------------------------------------
# Panel D: Curated Biological Enrichment Bubble Plot (excl. KEGG ribosomal artifact)
# ------------------------------------------------------------------------------
pull_terms <- function(grp, kind, pattern, src_lbl, top_n = 3) {
  df <- read_tsv(file.path(VKO, "enrichment", paste0(grp, "_", kind, ".tsv")), show_col_types = FALSE)
  if (nrow(df) == 0) return(NULL)
  df %>%
    filter(str_detect(Description, regex(pattern, ignore_case = TRUE)) & p.adjust < 0.05) %>%
    arrange(p.adjust) %>%
    slice_head(n = top_n) %>%
    transmute(
      group = grp_nice[grp],
      source = src_lbl,
      term = Description %>%
        str_remove("^HALLMARK_") %>%
        str_replace_all("_", " ") %>%
        str_to_sentence() %>%
        str_replace("Myc ", "MYC ") %>%
        str_replace("Atp ", "ATP "),
      Count,
      padj = p.adjust,
      neglog_padj = -log10(p.adjust)
    )
}

enr_bio <- bind_rows(
  pull_terms("CA2_Epithelial",     "hallmark", "MYC", "Hallmark"),
  pull_terms("CA2_Epithelial",     "go_bp",    "translation|ribosome biogenesis", "GO BP"),
  pull_terms("CA12_Epithelial",    "go_bp",    "gaseous exchange|surfactant|translation", "GO BP", top_n = 4),
  pull_terms("CA4_Endo1",          "hallmark", "ALLOGRAFT", "Hallmark"),
  pull_terms("CA4_Endo1",          "go_bp",    "translation|ribosome biogenesis", "GO BP"),
  pull_terms("PTGS2_Granulocytes", "go_bp",    "ATP biosynthetic|oxidative phosphorylation", "GO BP"),
  pull_terms("PTGS2_Granulocytes", "hallmark", "OXIDATIVE", "Hallmark"),
  pull_terms("PTGS2_Granulocytes", "kegg",     "Oxidative phosphorylation", "KEGG"),
  pull_terms("PTGDS_Fibro",        "hallmark", "ALLOGRAFT|MYC", "Hallmark"),
  pull_terms("PTGDS_Fibro",        "go_bp",    "translation|ribosome biogenesis", "GO BP")
) %>%
  mutate(
    group = factor(group, levels = c(
      "CA2 (Epithelial)", "CA12 (Epithelial, expl.)", "CA4 (Endo 1, all)",
      "PTGS2 (Granulocytes)", "PTGDS (Fibroblast)"
    )),
    term_lbl = paste0(term, " [", source, "]"),
    neglog_cap = pmin(neglog_padj, 25)
  )

# Keep clean readable order (non-translation specific terms grouped nicely)
term_ord <- enr_bio %>%
  group_by(term_lbl) %>% summarise(mx = max(neglog_cap), .groups = "drop") %>%
  arrange(mx) %>% pull(term_lbl)
enr_bio$term_lbl <- factor(enr_bio$term_lbl, levels = term_ord)

pD <- ggplot(enr_bio, aes(x = group, y = term_lbl, size = Count, color = neglog_cap)) +
  geom_point(alpha = 0.92) +
  scale_color_gradient(low = COL_BLUE, high = COL_RED, name = expression(-log[10]*"(FDR)"*"\n(cap 25)")) +
  scale_size_continuous(range = c(2.6, 7.0), breaks = c(5, 15, 30, 45), name = "Count") +
  labs(
    title = "Pathway Enrichment of Perturbed Subnetworks",
    subtitle = "KEGG 'Coronavirus disease' ribosomal artifact excluded; CA12/PTGS2 show surfactant & OXPHOS signatures",
    x = NULL, y = NULL
  ) +
  theme_jar_bw(8.0) +
  theme(
    axis.text.x = element_text(angle = 22, hjust = 1, size = 7.2, face = "bold", color = "#111111"),
    axis.text.y = element_text(size = 7.0, color = "#111111"),
    legend.position = "right",
    legend.key.height = unit(14, "pt"),
    legend.key.width = unit(8, "pt"),
    legend.title = element_text(size = 7.0, face = "bold"),
    legend.text = element_text(size = 6.8)
  )

# ------------------------------------------------------------------------------
# Panel E: PTGDS Fibroblast Top 10 Non-Ribosomal Perturbed Genes
# ------------------------------------------------------------------------------
ptgds_top <- dr_list[["PTGDS_Fibro"]] %>%
  filter(!is_ribo) %>%
  arrange(desc(Z)) %>%
  slice_head(n = 10) %>%
  arrange(Z) %>%
  mutate(gene = factor(gene, levels = gene))

pE <- ggplot(ptgds_top, aes(x = Z, y = gene)) +
  geom_segment(aes(x = 0, xend = Z, yend = gene), color = COL_OCH, linewidth = 1.45, alpha = 0.88) +
  geom_point(color = COL_RED, size = 4.0) +
  geom_text(aes(label = sprintf("%.2f", Z)), hjust = -0.38, size = 2.1, fontface = "bold", color = "#111111") +
  scale_x_continuous(limits = c(0, 3.25), breaks = seq(0, 3, 1)) +
  labs(
    title = "PTGDS KO (Fibroblast, n=1,500)",
    subtitle = "All 10 non-ribo genes FDR < 0.05 (links to GeoMx ADV)",
    x = "Perturbation Z-score", y = NULL
  ) +
  theme_jar_bw(8.1) +
  theme(axis.text.y = element_text(size = 7.6, face = "bold.italic", color = "#111111"))

# Assemble Fig 7
row1 <- (pA | pB) + plot_layout(widths = c(1.02, 1.05))
row3 <- (pD | pE) + plot_layout(widths = c(1.42, 0.78))

fig7 <- (row1 / pC / row3) +
  plot_layout(heights = c(0.95, 0.90, 1.05)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 13.5, face = "bold", color = "#111111", family = "sans"))

ggsave(file.path(OUT, "Fig7_VirtualKnockout_scTenifoldKnk.png"), fig7, width = 13.6, height = 11.6, dpi = 600, bg = "white")
ggsave(file.path(OUT, "Fig7_VirtualKnockout_scTenifoldKnk.pdf"), fig7, width = 13.6, height = 11.6, device = cairo_pdf, bg = "white")
cat("[OK] Saved Fig7_VirtualKnockout_scTenifoldKnk.png/.pdf\n")
