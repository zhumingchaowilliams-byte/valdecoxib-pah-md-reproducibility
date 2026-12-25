# ==============================================================================
# Fig 3 — Complete Single-Cell (GSE210248) & Spatial (GSE256539) Figure
# Microscopic 1:1 clone of JAR (2026) Fig 5 + GeoMx Spatial panel:
#   A. GSE210248 UMAP (22,704 cells, 6 major lung compartments, JAR Fig 5A style)
#   B. 25-gene Marker & COXIB Target Row Z-score Heatmap (JAR Fig 5B 1:1 clone)
#   C. Nebulosa-style cividis Kernel Density UMAPs: CA2, CA12, CA4, PTGS2, PTGDS
#      (JAR Fig 5D 1:1 clone!)
#   D. Target cell-type specificity dotplot (10 targets × 14 fine cell types)
#   E. GSE256539 GeoMx Spatial ROI differential heatmap (8 genes × 5 contrasts)
# ==============================================================================
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(pheatmap)
  library(grid)
  library(patchwork)
  library(viridis)
})

BASE  <- "E:/A案_低氧肺血管_方法数据包_20261225"
OUT   <- file.path(BASE, "figures_JAR_v3")
CACHE <- file.path(OUT, "data_cache")
RES1  <- file.path(BASE, "02_结果数据/01_环境基因组与靶点筛选_results")
RES2  <- file.path(BASE, "02_结果数据/02_上游筛查_server_results")

COL_RED  <- "#B83B33"
COL_BLUE <- "#54789C"
COL_OCH  <- "#CE8A39"
COL_TEAL <- "#5B9B96"

theme_jar_bw <- function(base_size = 8.8) {
  theme_bw(base_size = base_size, base_family = "sans") +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(color = "#111111", fill = NA, linewidth = 0.65),
      axis.text = element_text(color = "#111111", size = base_size - 0.8),
      axis.title = element_text(color = "#111111", size = base_size),
      axis.ticks = element_line(color = "#111111", linewidth = 0.45),
      plot.title = element_text(color = "#111111", size = base_size + 0.9, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(color = "#444444", size = base_size - 1.3, hjust = 0.5, margin = margin(b = 2)),
      plot.margin = margin(5, 7, 5, 6)
    )
}

sc_expr <- read_tsv(file.path(RES1, "sc_gene_by_celltype.tsv"), show_col_types = FALSE)
sp_key  <- read_tsv(file.path(RES1, "spatial_key_panel.tsv"), show_col_types = FALSE)
umap_kde_file <- file.path(CACHE, "GSE210248_umap_kde.tsv.gz")
has_umap <- file.exists(umap_kde_file)

# ------------------------------------------------------------------------------
# Panel A: GSE210248 UMAP (1:1 clone of JAR Fig 5A)
# ------------------------------------------------------------------------------
if (has_umap) {
  umap_df <- read_tsv(umap_kde_file, show_col_types = FALSE)
  ct_levels <- c("SMC", "Endothelial", "Fibroblast", "Epithelial", "Lymphoid", "Macrophage/Myeloid")
  umap_df <- umap_df %>%
    mutate(celltype = factor(celltype, levels = ct_levels))

  jar_ct_cols <- c(
    "SMC"                = "#B83B33",
    "Endothelial"        = "#54789C",
    "Fibroblast"         = "#CE8A39",
    "Epithelial"         = "#5B9B96",
    "Lymphoid"           = "#7F9AB3",
    "Macrophage/Myeloid" = "#C47B6E"
  )

  # Numbered badges matching JAR Fig 5A
  ct_num <- setNames(0:5, ct_levels)
  umap_df$ct_label <- factor(
    paste0(ct_num[as.character(umap_df$celltype)], "  ", umap_df$celltype),
    levels = paste0(0:5, "  ", ct_levels)
  )
  names(jar_ct_cols) <- levels(umap_df$ct_label)

  centroids <- umap_df %>%
    group_by(celltype, ct_label) %>%
    summarise(cx = median(UMAP_1), cy = median(UMAP_2), num = ct_num[as.character(first(celltype))], .groups = "drop")

  pA <- ggplot(umap_df, aes(x = UMAP_1, y = UMAP_2, color = ct_label)) +
    geom_point(size = 0.20, alpha = 0.68, stroke = 0) +
    geom_label(
      data = centroids, aes(x = cx, y = cy, label = num, fill = ct_label),
      inherit.aes = FALSE, color = "white", fontface = "bold", size = 2.8,
      label.padding = unit(0.14, "lines"), label.r = unit(0.45, "lines"), linewidth = 0.4,
      show.legend = FALSE
    ) +
    scale_color_manual(values = jar_ct_cols, name = NULL) +
    scale_fill_manual(values = jar_ct_cols) +
    labs(
      title = "GSE210248 Human PA (22,704 cells)",
      subtitle = "3 PAH vs 3 Donor lungs · 6 major compartments",
      x = "UMAP 1", y = "UMAP 2"
    ) +
    theme_classic(base_size = 8.6) +
    theme(
      axis.line = element_line(color = "#111111", linewidth = 0.6),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      axis.title = element_text(size = 8.4, color = "#111111"),
      plot.title = element_text(size = 9.8, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 7.2, color = "#444444", hjust = 0.5, margin = margin(b = 2)),
      legend.position = "bottom",
      legend.text = element_text(size = 7.1, color = "#111111"),
      legend.margin = margin(-2, 0, 0, 0),
      legend.key.size = unit(9, "pt")
    ) +
    guides(color = guide_legend(ncol = 2, override.aes = list(size = 2.8, alpha = 1)))
} else {
  stop("GSE210248_umap_kde.tsv.gz not found — run 03_prep_umap_density.py first!")
}

# ------------------------------------------------------------------------------
# Panel B: 1:1 Microscopic Clone of JAR Fig 5B — Z-Score Marker & Target Heatmap
# ------------------------------------------------------------------------------
marker_order <- c(
  "CNN1", "TAGLN", "ACTA2", "MYH11",
  "COL1A1", "DCN", "LUM",
  "CLDN5", "VWF", "PECAM1",
  "PTPRC", "CD3E", "MS4A1",
  "CD68", "CD14", "TPSAB1", "NKG7", "HBB",
  "CA2", "CA12", "CA4", "CA5B", "PTGS1", "PTGS2", "PTGDS"
)
marker_keep <- intersect(marker_order, unique(sc_expr$gene))

mat_df <- sc_expr %>%
  filter(gene %in% marker_keep) %>%
  select(gene, celltype, mean_expr) %>%
  pivot_wider(names_from = celltype, values_from = mean_expr, values_fill = 0)

mat <- as.matrix(mat_df[, -1])
rownames(mat) <- mat_df$gene
mat <- mat[marker_keep, , drop = FALSE]

mat_z <- t(apply(mat, 1, function(x) {
  s <- sd(x)
  if (is.na(s) || s == 0) return(rep(0, length(x)))
  (x - mean(x)) / s
}))
mat_z[mat_z >  3.0] <-  3.0
mat_z[mat_z < -2.0] <- -2.0

col_pref <- c(
  "SMC 1", "SMC 2", "Fibro", "Endo 1", "Endo 2", "Epithelial",
  "B cells", "T cells", "T / NK cells", "NK cells",
  "Mono / Macs", "DC", "Granulocytes", "Mast cells"
)
col_ord <- intersect(col_pref, colnames(mat_z))
mat_z <- mat_z[, col_ord, drop = FALSE]

jar_hm_cols <- colorRampPalette(c("#587DA3", "#C7D5E2", "#F7F7F7", "#E4A79E", "#C55044"))(100)
breaks_z <- seq(-2.0, 3.0, length.out = 101)

row_ann <- data.frame(
  Type = factor(ifelse(rownames(mat_z) %in% c("CA2","CA12","CA4","CA5B","PTGS1","PTGS2","PTGDS"),
                       "Target", "Marker"), levels = c("Marker", "Target")),
  row.names = rownames(mat_z)
)
ann_cols <- list(Type = c(Marker = "#8FA6BA", Target = COL_RED))

ph <- pheatmap(
  mat_z,
  color = jar_hm_cols,
  breaks = breaks_z,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  clustering_method = "ward.D2",
  gaps_col = c(2, 3, 5, 6, 10),
  annotation_row = row_ann,
  annotation_colors = ann_cols,
  annotation_names_row = FALSE,
  border_color = "#FFFFFF",
  fontsize_row = 7.3,
  fontsize_col = 7.5,
  angle_col = 45,
  treeheight_row = 20,
  main = "Canonical Markers & COXIB Targets (Row Z-score)",
  silent = TRUE
)
pB_grob <- wrap_elements(full = ph$gtable)

# ------------------------------------------------------------------------------
# Panel C: 1:1 Microscopic Clone of JAR Fig 5D — cividis Kernel Density UMAPs
# ------------------------------------------------------------------------------
dens_specs <- list(
  list(gene = "CA2",   sub = "Peak: Epithelial (47.8%)"),
  list(gene = "CA12",  sub = "Peak: Epithelial (9.7%)"),
  list(gene = "CA4",   sub = "Peak: Endo 1 (17.0%)"),
  list(gene = "PTGS2", sub = "Peak: Myeloid (19–30%)"),
  list(gene = "PTGDS", sub = "Peak: Fibroblast (43.9%)")
)

d_plots <- lapply(dens_specs, function(sp) {
  kcol <- paste0(sp$gene, "_kde")
  df_ord <- umap_df %>% arrange(.data[[kcol]])
  ggplot(df_ord, aes(x = UMAP_1, y = UMAP_2, color = .data[[kcol]])) +
    geom_point(size = 0.22, stroke = 0) +
    scale_color_viridis_c(
      option = "cividis", limits = c(0, 1),
      breaks = c(0, 1), labels = c("Low", "High"),
      name = "Density"
    ) +
    labs(title = sp$gene, subtitle = sp$sub, x = "UMAP 1", y = "UMAP 2") +
    theme_jar_bw(7.8) +
    theme(
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      axis.title = element_text(size = 7.1),
      plot.title = element_text(size = 9.0, face = "bold.italic"),
      plot.subtitle = element_text(size = 6.3, color = "#444444"),
      legend.key.height = unit(16, "pt"),
      legend.key.width = unit(7, "pt"),
      legend.title = element_text(size = 7.0, face = "bold"),
      legend.text = element_text(size = 6.7),
      plot.margin = margin(4, 3, 4, 3)
    )
})

pC_row <- wrap_elements(full = (wrap_plots(d_plots, nrow = 1) + plot_layout(guides = "collect")))

# ------------------------------------------------------------------------------
# Panel D: Core Target Cell-Type Specificity Dotplot (sc_gene_by_celltype.tsv)
# ------------------------------------------------------------------------------
tgt_genes <- c("CA2", "CA12", "CA4", "CA5B", "CA13", "PTGS1", "PTGS2", "PTGDS", "PTGIS", "PTGES")
dot_df <- sc_expr %>%
  filter(gene %in% tgt_genes) %>%
  mutate(
    gene = factor(gene, levels = tgt_genes),
    celltype = factor(celltype, levels = rev(col_ord))
  )

pD <- ggplot(dot_df, aes(x = gene, y = celltype, size = pct_expr, color = mean_expr)) +
  geom_point(alpha = 0.94) +
  scale_size_continuous(range = c(0.6, 5.8), breaks = c(5, 20, 40, 60), name = "% expr.") +
  scale_color_gradient(low = "#D6E0EA", high = COL_RED, name = "Mean\nlog1p") +
  labs(
    title = "Target Cell-Type Specificity (14 fine types)",
    subtitle = "CA2 (47.8%) & CA12 (9.7%) peak in Epithelial, NOT SMC/Endo",
    x = NULL, y = NULL
  ) +
  theme_jar_bw(8.4) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1, face = "bold.italic", size = 7.7, color = "#111111"),
    axis.text.y = element_text(size = 7.4, color = "#111111"),
    plot.subtitle = element_text(size = 7.0, color = COL_RED, hjust = 0.5, face = "bold"),
    legend.key.size = unit(9, "pt"),
    legend.key.height = unit(11, "pt"),
    legend.text = element_text(size = 6.9),
    legend.title = element_text(size = 7.2, face = "bold")
  )

# ------------------------------------------------------------------------------
# Panel E: GSE256539 GeoMx Spatial ROI Differential Heatmap
# ------------------------------------------------------------------------------
sp_long <- bind_rows(
  sp_key %>% transmute(gene, contrast = "ADV",      logFC = ADV_logFC,      adjP = ADV_adjP),
  sp_key %>% transmute(gene, contrast = "IM",       logFC = IM_logFC,       adjP = IM_adjP),
  sp_key %>% transmute(gene, contrast = "LESvsADV", logFC = LESvsADV_logFC, adjP = LESvsADV_adjP),
  sp_key %>% transmute(gene, contrast = "LESvsIM",  logFC = LESvsIM_logFC,  adjP = LESvsIM_adjP),
  sp_key %>% transmute(gene, contrast = "OBLvsIM",  logFC = OBLvsIM_logFC,  adjP = OBLvsIM_adjP)
) %>%
  mutate(
    gene = factor(gene, levels = rev(sp_key$gene)),
    contrast = factor(contrast, levels = c("ADV", "IM", "LESvsADV", "LESvsIM", "OBLvsIM")),
    stars = case_when(adjP < 0.01 ~ "**", adjP < 0.05 ~ "*", TRUE ~ ""),
    lbl = paste0(sprintf("%+.2f", logFC), stars),
    tcol = ifelse(abs(logFC) > 0.38, "white", "#111111")
  )

pE <- ggplot(sp_long, aes(x = contrast, y = gene, fill = logFC)) +
  geom_tile(color = "white", linewidth = 0.65) +
  geom_text(aes(label = lbl, color = tcol), size = 2.4,
            fontface = ifelse(sp_long$stars != "", "bold", "plain"), show.legend = FALSE) +
  scale_color_identity() +
  scale_fill_gradient2(
    low = "#587DA3", mid = "#F7F7F7", high = "#C55044",
    midpoint = 0, limits = c(-0.62, 0.62), name = expression(log[2]*"FC")
  ) +
  labs(
    title = "GeoMx Spatial ROIs (GSE256539, 220 ROIs)",
    subtitle = "CA2, CA12, CA5B, CA9 & PTGS1: NOT on GeoMx panel",
    x = "ROI Contrast", y = NULL,
    caption = "*adjP < 0.05, **adjP < 0.01 (PTGDS: ADV adjP=0.005; LESvsADV adjP=0.0035)\nPseudobulk 3 vs 3 scRNA: 0 targets FDR < 0.05 (all adjP > 0.98)"
  ) +
  theme_jar_bw(8.4) +
  theme(
    axis.text.x = element_text(angle = 25, hjust = 1, size = 7.7, face = "bold", color = "#111111"),
    axis.text.y = element_text(size = 7.9, face = "bold.italic", color = "#111111"),
    plot.subtitle = element_text(size = 6.9, color = "#555555", hjust = 0.5, face = "italic"),
    plot.caption = element_text(size = 6.4, color = "#444444", hjust = 0.5),
    legend.key.height = unit(18, "pt"),
    legend.key.width = unit(7, "pt"),
    legend.title = element_text(size = 7.3, face = "bold"),
    legend.text = element_text(size = 6.8)
  )

# Assemble Fig 3: 3 crisp rows (A | B) / C / (D | E)
row1 <- (pA | pB_grob) + plot_layout(widths = c(0.92, 1.38))
row3 <- (pD | pE)      + plot_layout(widths = c(1.22, 0.92))

fig3 <- (row1 / pC_row / row3) +
  plot_layout(heights = c(1.18, 0.68, 0.94)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 13.5, face = "bold", color = "#111111", family = "sans"))

ggsave(file.path(OUT, "Fig3_scRNA_Spatial.png"), fig3, width = 13.2, height = 13.0, dpi = 600, bg = "white")
ggsave(file.path(OUT, "Fig3_scRNA_Spatial.pdf"), fig3, width = 13.2, height = 13.0, device = cairo_pdf, bg = "white")
cat("[OK] Saved complete Fig3_scRNA_Spatial.png/.pdf with UMAP + cividis KDE!\n")
