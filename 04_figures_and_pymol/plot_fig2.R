# ==============================================================================
# Fig 2 — Environmental Anchor, 2D Chemical Structures, ChEMBL SAR & Enrichment
# Authentic JAR (2026) style: Fig 2A-B (Structures+SMILES) + SAR Potency Heatmap
# + Fig 3C (Horizontal Enrichment Bar/Lollipop) + Fig 3E (GeneRatio Bubble Plot)
# ==============================================================================
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(cowplot)
  library(png)
  library(grid)
  library(readr)
  library(stringr)
})

BASE <- "E:/A案_低氧肺血管_方法数据包_20261225"
OUT  <- file.path(BASE, "figures_JAR_v3")
RES1 <- file.path(BASE, "02_结果数据/01_环境基因组与靶点筛选_results")
RES2 <- file.path(BASE, "02_结果数据/02_上游筛查_server_results")
PAN  <- file.path(OUT, "panels")

COL_RED  <- "#B83B33"
COL_BLUE <- "#54789C"
COL_OCH  <- "#CE8A39"
COL_TEAL <- "#5B9B96"

theme_jar_bw <- function(base_size = 9.2) {
  theme_bw(base_size = base_size, base_family = "sans") +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(color = "#111111", fill = NA, linewidth = 0.65),
      axis.text = element_text(color = "#111111", size = base_size - 0.8),
      axis.title = element_text(color = "#111111", size = base_size),
      axis.ticks = element_line(color = "#111111", linewidth = 0.5),
      plot.title = element_text(color = "#111111", size = base_size + 1.0, face = "bold", hjust = 0.5),
      plot.margin = margin(6, 10, 6, 8)
    )
}

# ------------------------------------------------------------------------------
# Panel A: 3 RDKit 2D Chemical Structures + SMILES (JAR Fig 2A-B style)
# ------------------------------------------------------------------------------
make_chem_card <- function(img_file, name, smi, role_tag, role_col) {
  img <- readPNG(file.path(PAN, img_file))
  ggdraw() +
    draw_label(name, x = 0.5, y = 0.93, size = 10.5, fontface = "bold", color = "#111111") +
    draw_label(smi, x = 0.5, y = 0.84, size = 6.2, color = "#333333") +
    draw_image(img, x = 0.02, y = 0.09, width = 0.96, height = 0.74) +
    draw_label(role_tag, x = 0.5, y = 0.04, size = 7.4, fontface = "bold", color = role_col)
}

c1 <- make_chem_card(
  "chem_celecoxib.png", "Celecoxib",
  "Cc1ccc(-c2cc(C(F)(F)F)nn2-c2ccc(S(N)(=O)=O)cc2)cc1",
  "Primary sulfonamide (-SO2NH2) · CA inhibitor", COL_RED
)
c2 <- make_chem_card(
  "chem_valdecoxib.png", "Valdecoxib (plateau-water anchor)",
  "Cc1onc(-c2ccccc2)c1-c1ccc(S(N)(=O)=O)cc1",
  "NTS 7/15 samples · rank #16/1,288 · resp. 1.39×10⁷ (L2–5)*", COL_RED
)
c3 <- make_chem_card(
  "chem_etoricoxib.png", "Etoricoxib (negative control)",
  "Cc1ccc(-c2ncc(Cl)cc2-c2ccc(S(C)(=O)=O)cc2)cn1",
  "Methylsulfonyl (-SO2CH3) · 0 CA hits in ChEMBL", COL_BLUE
)

pA <- (c1 | c2 | c3) /
  wrap_elements(full = grid::textGrob(
    "*Tibetan Plateau drinking & glacial water LC-QTOF non-target screening: semi-quantitative peak response only (Schymanski Level 2–5), NOT ng/L concentration.",
    gp = grid::gpar(fontsize = 7.4, col = "#444444", fontface = "italic")
  )) +
  plot_layout(heights = c(1.0, 0.09))

# ------------------------------------------------------------------------------
# Panel B: ChEMBL Primary-Target SAR Potency Matrix (19 targets <= 1000 nM)
# ------------------------------------------------------------------------------
ta <- read_tsv(file.path(RES1, "target_availability.tsv"), show_col_types = FALSE) %>%
  filter(affinity_tier == "<=1000") %>%
  mutate(
    pAff = -log10(best_nM / 1e9),
    is_ca = grepl("^CA[0-9]", gene),
    has_cel = grepl("Celecoxib", compounds),
    has_val = grepl("Valdecoxib", compounds),
    has_eto = grepl("Etoricoxib", compounds)
  ) %>%
  arrange(desc(is_ca), best_nM)

gene_ord <- rev(ta$gene)
sar_df <- bind_rows(
  ta %>% transmute(gene, drug = "Celecoxib\n(-SO₂NH₂)",  present = has_cel, pAff = ifelse(has_cel, pAff, NA), nM = ifelse(has_cel, best_nM, NA)),
  ta %>% transmute(gene, drug = "Valdecoxib\n(-SO₂NH₂)", present = has_val, pAff = ifelse(has_val, pAff, NA), nM = ifelse(has_val, best_nM, NA)),
  ta %>% transmute(gene, drug = "Etoricoxib\n(-SO₂CH₃)", present = has_eto, pAff = ifelse(has_eto, pAff, NA), nM = ifelse(has_eto, best_nM, NA))
) %>%
  mutate(
    gene = factor(gene, levels = gene_ord),
    drug = factor(drug, levels = c("Celecoxib\n(-SO₂NH₂)", "Valdecoxib\n(-SO₂NH₂)", "Etoricoxib\n(-SO₂CH₃)")),
    lbl = case_when(
      !present ~ "—",
      nM < 10  ~ sprintf("%.2f nM", nM),
      nM < 100 ~ sprintf("%.1f nM", nM),
      TRUE     ~ sprintf("%.0f nM", nM)
    ),
    tcol = ifelse(!is.na(pAff) & pAff > 7.6, "white", "#111111")
  )

pB <- ggplot(sar_df, aes(x = drug, y = gene, fill = pAff)) +
  geom_tile(color = "white", linewidth = 0.65) +
  geom_text(aes(label = lbl, color = tcol), size = 2.4, show.legend = FALSE) +
  scale_color_identity() +
  scale_fill_gradient2(
    low = "#EDF2F7", mid = "#E4A088", high = COL_RED,
    midpoint = 7.0, na.value = "#F2F2F2",
    limits = c(5.9, 9.4),
    name = expression(pActivity)
  ) +
  labs(
    title = "ChEMBL Primary Targets (≤1,000 nM, n=19)",
    x = NULL, y = NULL,
    caption = "Class-level best potency shown per target; Etoricoxib has 0 CA records"
  ) +
  theme_jar_bw(base_size = 8.8) +
  theme(
    axis.text.x = element_text(size = 8.0, face = "bold", color = "#111111"),
    axis.text.y = element_text(size = 7.6, face = "italic", color = "#111111"),
    legend.key.height = unit(22, "pt"),
    legend.key.width = unit(8, "pt"),
    legend.title = element_text(size = 7.8, face = "bold"),
    legend.text = element_text(size = 7.2),
    plot.caption = element_text(size = 6.7, color = "#444444", hjust = 0.5)
  )

# ------------------------------------------------------------------------------
# Panel C: Hallmark Enrichment Lollipop Bars (exact JAR Fig 3C style)
# ------------------------------------------------------------------------------
enr <- read_tsv(file.path(RES2, "enrich_pah_deg_hallmark.tsv"), show_col_types = FALSE) %>%
  arrange(FDR) %>%
  slice_head(n = 12) %>%
  mutate(
    pathway = str_remove(set, "^HALLMARK_") %>%
      str_replace_all("_", " ") %>%
      str_to_title() %>%
      str_replace("Tnfa", "TNFα") %>%
      str_replace("Nfkb", "NF-κB") %>%
      str_replace("Il6 Jak Stat3", "IL-6/JAK/STAT3") %>%
      str_replace("Kras", "KRAS"),
    neglog_fdr = -log10(FDR),
    ratio = hit / size_bg,
    cat = case_when(
      grepl("Inflam|Allograft|Complement|TNF|Interferon|IL-6", pathway) ~ "Immune / Inflammation",
      grepl("Epithelial|Angiogenesis|KRAS", pathway) ~ "Remodeling / Signaling",
      TRUE ~ "Metabolism / Hormone"
    ),
    cat = factor(cat, levels = c("Immune / Inflammation", "Remodeling / Signaling", "Metabolism / Hormone"))
  )

pw_ord <- rev(enr$pathway)
enr <- enr %>% mutate(pathway = factor(pathway, levels = pw_ord))

pC <- ggplot(enr, aes(x = neglog_fdr, y = pathway, color = cat)) +
  geom_segment(aes(x = 0, xend = neglog_fdr, yend = pathway), linewidth = 1.6, alpha = 0.85) +
  geom_point(aes(size = hit), alpha = 0.95) +
  geom_text(aes(label = hit), color = "white", size = 2.1, fontface = "bold", show.legend = FALSE) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "#555555", linewidth = 0.45) +
  scale_color_manual(values = c(
    "Immune / Inflammation"  = COL_BLUE,
    "Remodeling / Signaling" = COL_RED,
    "Metabolism / Hormone"   = COL_OCH
  ), name = "Category") +
  scale_size_continuous(range = c(4.2, 7.6), breaks = c(5, 10, 15, 20), name = "Genes") +
  labs(
    title = "PAH DEG Hallmark Enrichment",
    x = expression(-log[10]("FDR")),
    y = NULL
  ) +
  theme_jar_bw(base_size = 8.8) +
  theme(
    axis.text.y = element_text(size = 7.5, color = "#111111"),
    legend.position = "right",
    legend.key.size = unit(10, "pt"),
    legend.text = element_text(size = 7.2),
    legend.title = element_text(size = 7.8, face = "bold")
  ) +
  guides(color = guide_legend(override.aes = list(size = 3.2)))

# ------------------------------------------------------------------------------
# Panel D: Hallmark GeneRatio Bubble Plot (exact JAR Fig 3E style)
# ------------------------------------------------------------------------------
pD <- ggplot(enr, aes(x = ratio, y = pathway, size = hit, color = FDR)) +
  geom_point(alpha = 0.92) +
  scale_color_gradient(
    low = COL_RED, high = COL_BLUE,
    trans = "log10",
    labels = function(x) format(x, scientific = TRUE, digits = 1),
    name = "FDR"
  ) +
  scale_size_continuous(range = c(2.6, 6.8), breaks = c(5, 10, 15, 20), name = "Count") +
  labs(
    title = "Hallmark GeneRatio Profile",
    x = "GeneRatio (hits / set size)",
    y = NULL
  ) +
  theme_jar_bw(base_size = 8.8) +
  theme(
    axis.text.y = element_text(size = 7.5, color = "#111111"),
    legend.key.height = unit(14, "pt"),
    legend.key.width = unit(8, "pt"),
    legend.text = element_text(size = 7.0),
    legend.title = element_text(size = 7.8, face = "bold")
  )

# Assemble Fig 2: A spanning top, B on left bottom, C/D stacked right bottom
bottom_right <- pC / pD + plot_layout(heights = c(1, 1))
bottom_row   <- (pB | bottom_right) + plot_layout(widths = c(0.86, 1.38))

fig2 <- (wrap_elements(full = pA) / bottom_row) +
  plot_layout(heights = c(0.46, 1.18)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 13.5, face = "bold", color = "#111111", family = "sans"))

ggsave(file.path(OUT, "Fig2_SAR_Enrichment.png"), fig2, width = 12.6, height = 10.8, dpi = 600, bg = "white")
ggsave(file.path(OUT, "Fig2_SAR_Enrichment.pdf"), fig2, width = 12.6, height = 10.8, device = cairo_pdf, bg = "white")
cat("[OK] Saved Fig2_SAR_Enrichment.png/.pdf\n")
