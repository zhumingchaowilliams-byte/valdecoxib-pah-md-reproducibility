# ==============================================================================
# Fig 1 — Human PAH Transcriptomics, WGCNA Modules & Three-Layer Intersection
# Authentic JAR (2026) style: Fig 1B (Volcano) + Fig 1E (Module-Trait) +
# Hypoxia Meta-Z scatter + Fig 2E (3-circle Venn + dashed gene callout box)
# ==============================================================================
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(ggrepel)
  library(patchwork)
  library(readr)
  library(scales)
})

BASE <- "E:/A案_低氧肺血管_方法数据包_20261225"
OUT  <- file.path(BASE, "figures_JAR_v3")
RES1 <- file.path(BASE, "02_结果数据/01_环境基因组与靶点筛选_results")
RES2 <- file.path(BASE, "02_结果数据/02_上游筛查_server_results")
GS   <- file.path(BASE, "02_结果数据/04_基因集_genesets")

# JAR exact muted scientific palette
COL_RED  <- "#B83B33"
COL_BLUE <- "#54789C"
COL_OCH  <- "#CE8A39"
COL_TEAL <- "#5B9B96"
COL_GREY <- "#C6C6C6"
COL_TXT  <- "#111111"

theme_jar_bw <- function(base_size = 9.5) {
  theme_bw(base_size = base_size, base_family = "sans") +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(color = "#111111", fill = NA, linewidth = 0.65),
      axis.text = element_text(color = "#111111", size = base_size - 0.8),
      axis.title = element_text(color = "#111111", size = base_size, face = "plain"),
      axis.ticks = element_line(color = "#111111", linewidth = 0.5),
      plot.title = element_text(color = "#111111", size = base_size + 0.8, face = "bold", hjust = 0.5),
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.text = element_text(size = base_size - 1.2, color = "#111111"),
      legend.title = element_text(size = base_size - 0.8, face = "bold", color = "#111111"),
      plot.margin = margin(8, 10, 6, 8)
    )
}

# ------------------------------------------------------------------------------
# Panel A: Human PAH Volcano Plot (exact JAR Fig 1B style)
# ------------------------------------------------------------------------------
de <- read_tsv(file.path(RES2, "pah_de_full.tsv"), show_col_types = FALSE) %>%
  mutate(
    neglog10_fdr = -log10(pmax(adj.P.Val, 1e-12)),
    status = case_when(
      adj.P.Val < 0.05 & logFC >  0.585 ~ "Up (168)",
      adj.P.Val < 0.05 & logFC < -0.585 ~ "Down (130)",
      TRUE ~ "Not sig."
    ),
    status = factor(status, levels = c("Down (130)", "Not sig.", "Up (168)"))
  )

label_genes <- c("CA2", "CA12", "CA4", "PTGS1", "PTGS2", "PTGDS", "LTBP1", "PDE3A", "RNASE2", "CSF3R")
de_lbl <- de %>% filter(symbol %in% label_genes)

pA <- ggplot(de, aes(x = logFC, y = neglog10_fdr, color = status)) +
  geom_point(data = filter(de, status == "Not sig."), size = 0.9, alpha = 0.55) +
  geom_point(data = filter(de, status != "Not sig."), size = 1.45, alpha = 0.88) +
  geom_vline(xintercept = c(-0.585, 0.585), linetype = "dashed", color = "#555555", linewidth = 0.45) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#555555", linewidth = 0.45) +
  geom_text_repel(
    data = de_lbl,
    aes(label = symbol),
    color = "#111111",
    bg.color = "white",
    bg.r = 0.14,
    fontface = ifelse(de_lbl$symbol %in% c("CA2", "CA12", "CA4", "PTGS1", "PTGS2"), "bold.italic", "italic"),
    size = 2.85,
    box.padding = 0.48,
    point.padding = 0.34,
    force = 3.2,
    segment.color = "#444444",
    segment.size = 0.35,
    max.overlaps = 20,
    min.segment.length = 0.08,
    seed = 42
  ) +
  scale_color_manual(
    values = c("Down (130)" = COL_BLUE, "Not sig." = COL_GREY, "Up (168)" = COL_RED),
    name = NULL
  ) +
  labs(
    title = "Human PAH vs Control (GSE117261)",
    x = expression(log[2]("Fold Change")),
    y = expression(-log[10]("FDR"))
  ) +
  coord_cartesian(xlim = c(-2.3, 2.3), ylim = c(0, 11.2)) +
  theme_jar_bw() +
  theme(
    legend.position = "top",
    legend.margin = margin(0, 0, -4, 0),
    legend.box.spacing = unit(2, "pt")
  ) +
  guides(color = guide_legend(override.aes = list(size = 2.6, alpha = 1)))

# ------------------------------------------------------------------------------
# Panel B: WGCNA Module-Trait Heatmap (exact JAR Fig 1E clone)
# ------------------------------------------------------------------------------
mt <- read_tsv(file.path(RES2, "pah_wgcna_module_trait.tsv"), show_col_types = FALSE)
mt_top <- mt %>%
  filter(p < 0.05) %>%
  arrange(desc(abs(cor))) %>%
  mutate(
    mod_label = ifelse(
      module == "ME0",
      "ME0 (grey, excl.)*",
      paste0(module, " (n=", n, ")")
    )
  )

# Symmetric 2-column matrix: Control (-cor) vs PAH (+cor), mirroring JAR Fig 1E
mod_order <- rev(mt_top$mod_label)
mt_long <- bind_rows(
  mt_top %>% transmute(mod_label, module, trait = "Control", r = -cor, p = p),
  mt_top %>% transmute(mod_label, module, trait = "PAH",     r =  cor, p = p)
) %>%
  mutate(
    mod_label = factor(mod_label, levels = mod_order),
    trait = factor(trait, levels = c("Control", "PAH")),
    p_txt = ifelse(p < 0.001, sprintf("%.1e", p), sprintf("%.3f", p)),
    cell_txt = sprintf("%.2f\n(%s)", r, p_txt),
    txt_col = ifelse(abs(r) > 0.52, "#FFFFFF", "#111111")
  )

# Module color swatch strip (left bar mimicking JAR Fig 1E)
swatch_cols <- c(
  ME21 = "#54789C", ME14 = "#6F8FAF", ME3 = "#B83B33", ME0 = "#A8A8A8",
  ME18 = "#7F99B2", ME20 = "#C76357", ME5 = "#8FA6BA", ME7 = "#9FB2C4",
  ME13 = "#CF7A6B", ME10 = "#D8937E", ME8 = "#CE8A39", ME29 = "#5B9B96",
  ME11 = "#B3C3D0", ME19 = "#C0CDD7", ME9 = "#CBD5DD", ME6 = "#E0B29F"
)
mt_sw <- mt_top %>%
  mutate(
    mod_label = factor(mod_label, levels = mod_order),
    fill_col = swatch_cols[module]
  )

pB <- ggplot(mt_long, aes(x = trait, y = mod_label, fill = r)) +
  geom_tile(color = "#FFFFFF", linewidth = 0.6) +
  geom_text(aes(label = cell_txt, color = txt_col), size = 2.25, lineheight = 0.92, show.legend = FALSE) +
  geom_tile(
    data = mt_sw,
    aes(x = 0.42, y = mod_label),
    inherit.aes = FALSE,
    fill = mt_sw$fill_col,
    color = "#333333",
    linewidth = 0.25,
    width = 0.11, height = 0.88
  ) +
  scale_color_identity() +
  scale_fill_gradient2(
    low = "#587DA3", mid = "#F7F7F7", high = "#C55044",
    midpoint = 0, limits = c(-0.8, 0.8),
    name = "r"
  ) +
  scale_x_discrete(expand = expansion(add = c(0.66, 0.50))) +
  labs(title = "WGCNA Module–Trait Relationships", x = NULL, y = NULL,
       caption = "*ME0 (grey, unassigned) excluded from hub genes") +
  theme_minimal(base_size = 9.0, base_family = "sans") +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(color = "#111111", size = 8.8, face = "bold"),
    axis.text.y = element_text(color = "#111111", size = 7.4),
    plot.title = element_text(color = "#111111", size = 10.3, face = "bold", hjust = 0.5),
    plot.caption = element_text(color = "#444444", size = 6.9, hjust = 0.5, margin = margin(t = 2)),
    legend.position = "right",
    legend.key.height = unit(24, "pt"),
    legend.key.width = unit(8, "pt"),
    legend.text = element_text(size = 7.5),
    legend.title = element_text(size = 8.0, face = "bold"),
    plot.margin = margin(8, 6, 4, 4)
  )

# ------------------------------------------------------------------------------
# Panel C: Rat Chronic Hypoxia Meta-Z vs Human PAH logFC (45 ChEMBL targets)
# ------------------------------------------------------------------------------
ta <- read_tsv(file.path(RES1, "target_availability.tsv"), show_col_types = FALSE) %>%
  filter(!is.na(Z_hyp) & !is.na(logFC_pah)) %>%
  mutate(
    grp = case_when(
      grepl("^CA[0-9]", gene) ~ "Carbonic anhydrase (CA)",
      gene %in% c("PTGS1", "PTGS2", "PTGES") ~ "COX / PG pathway",
      affinity_tier == "<=1000" ~ "Other primary (≤1 μM)",
      TRUE ~ "Weak / >1 μM"
    ),
    grp = factor(grp, levels = c("Carbonic anhydrase (CA)", "COX / PG pathway", "Other primary (≤1 μM)", "Weak / >1 μM"))
  )

lbl_c <- ta %>% filter(gene %in% c("CA2", "CA12", "CA4", "CA5B", "PTGS1", "PTGS2", "ALOX15", "SLC6A4", "SLC29A1", "CYP2D6"))

pC <- ggplot(ta, aes(x = Z_hyp, y = logFC_pah, color = grp, shape = grp)) +
  geom_hline(yintercept = c(-0.585, 0.585), linetype = "dashed", color = "#888888", linewidth = 0.4) +
  geom_vline(xintercept = c(-1.96, 1.96), linetype = "dashed", color = "#888888", linewidth = 0.4) +
  geom_hline(yintercept = 0, color = "#CCCCCC", linewidth = 0.35) +
  geom_vline(xintercept = 0, color = "#CCCCCC", linewidth = 0.35) +
  geom_point(size = 2.6, alpha = 0.90) +
  geom_text_repel(
    data = lbl_c, aes(label = gene),
    color = "#111111", fontface = "bold.italic", size = 2.7,
    box.padding = 0.34, point.padding = 0.25,
    segment.color = "#555555", segment.size = 0.32,
    max.overlaps = 20, seed = 11
  ) +
  scale_color_manual(values = c(
    "Carbonic anhydrase (CA)" = COL_RED,
    "COX / PG pathway"        = COL_OCH,
    "Other primary (≤1 μM)"   = COL_TEAL,
    "Weak / >1 μM"            = "#8C8C8C"
  ), name = NULL) +
  scale_shape_manual(values = c(16, 17, 15, 1), name = NULL) +
  annotate("text", x = -4.65, y = 0.88,
           label = "GSEA Hypoxia Hallmark:\nGSE159668 NES=1.99\nGSE8078 NES=1.95\nGSE117261 NES=1.26",
           hjust = 0, vjust = 1, size = 2.45, color = "#333333", lineheight = 1.05) +
  labs(
    title = "Rat Hypoxia Meta-Z vs Human PAH Expression",
    x = "Rat chronic hypoxia meta-Z (GSE159668 / GSE8078)",
    y = expression("Human PAH " * log[2]("FC") * " (GSE117261)")
  ) +
  coord_cartesian(xlim = c(-4.8, 3.0), ylim = c(-0.68, 0.92)) +
  theme_jar_bw() +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 7.4),
    legend.margin = margin(-2, 0, 0, 0),
    legend.key.size = unit(10, "pt")
  ) +
  guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

# ------------------------------------------------------------------------------
# Panel D: Classic 3-Circle Venn Diagram + Dashed Gene Callout (exact JAR Fig 2E)
# ------------------------------------------------------------------------------
make_circle <- function(cx, cy, r, n = 200) {
  th <- seq(0, 2 * pi, length.out = n)
  data.frame(x = cx + r * cos(th), y = cy + r * sin(th))
}

# Verified exact counts (excl. ME0 grey):
#   DEGs (adjP<0.05, |logFC|>0.585): 298  -> only=123, DE∩Hub=173, DE∩Prim=2, all3=0
#   WGCNA hubs (excl. ME0 grey):   1580  -> only=1406, DE∩Hub=173, Hub∩Prim=1, all3=0
#   ChEMBL primary (<=1000 nM):      19  -> only=16, DE∩Prim=2, Hub∩Prim=1, all3=0
c_de   <- make_circle(-0.78,  0.48, 1.18)
c_prim <- make_circle( 0.78,  0.48, 1.18)
c_hub  <- make_circle( 0.00, -0.78, 1.18)

callout_lines <- c(
  "Key overlaps:",
  "CA12  (DEGs ∩ Prim)",
  "CA2   (DEGs ∩ Prim)",
  "CA4   (Hubs ∩ Prim)",
  "─────────────────",
  "Context markers:",
  "PTGS1 (adjP=0.022)",
  "PTGS2 (ctrl, ns)",
  "─────────────────",
  "3-layer w/ hypoxia = 0"
)

pD <- ggplot() +
  geom_polygon(data = c_de,   aes(x, y), fill = COL_RED,  alpha = 0.80, color = "white", linewidth = 1.6) +
  geom_polygon(data = c_prim, aes(x, y), fill = COL_BLUE, alpha = 0.78, color = "white", linewidth = 1.6) +
  geom_polygon(data = c_hub,  aes(x, y), fill = COL_OCH,  alpha = 0.80, color = "white", linewidth = 1.6) +
  # Set titles
  annotate("text", x = -1.25, y =  1.83, label = "PAH DEGs (298)",       size = 3.1, fontface = "bold", color = COL_RED) +
  annotate("text", x =  1.25, y =  1.83, label = "ChEMBL ≤1 μM (19)",    size = 3.1, fontface = "bold", color = COL_BLUE) +
  annotate("text", x =  0.00, y = -2.14, label = "WGCNA Hubs (1,580)*",  size = 3.1, fontface = "bold", color = "#9E651E") +
  # Region counts
  annotate("text", x = -1.16, y =  0.65, label = "123",   size = 3.8, fontface = "bold", color = "white") +
  annotate("text", x =  1.16, y =  0.65, label = "16",    size = 3.8, fontface = "bold", color = "white") +
  annotate("text", x =  0.00, y = -1.16, label = "1,406", size = 3.8, fontface = "bold", color = "white") +
  annotate("text", x =  0.00, y =  0.80, label = "2",     size = 3.6, fontface = "bold", color = "white") +
  annotate("text", x = -0.64, y = -0.34, label = "173",   size = 3.6, fontface = "bold", color = "white") +
  annotate("text", x =  0.64, y = -0.34, label = "1",     size = 3.6, fontface = "bold", color = "white") +
  annotate("text", x =  0.00, y =  0.06, label = "0",     size = 4.0, fontface = "bold", color = "#111111") +
  # Dashed connector line + JAR Fig 2E gene callout box
  annotate("segment", x = 1.98, y = 0.06, xend = 2.38, yend = 0.06, linetype = "dashed", color = "#555555", linewidth = 0.55) +
  annotate("rect", xmin = 2.38, xmax = 4.46, ymin = -1.62, ymax = 1.60,
           fill = "#FAFAFA", color = "#666666", linetype = "dashed", linewidth = 0.65) +
  annotate("text", x = 2.52, y = 1.38,
           label = paste(callout_lines, collapse = "\n"),
           hjust = 0, vjust = 1, size = 2.55, color = "#111111", lineheight = 1.28, family = "sans") +
  coord_fixed(xlim = c(-2.22, 4.60), ylim = c(-2.36, 2.08), clip = "off") +
  labs(title = "Target–Disease–Module Intersection") +
  theme_void(base_family = "sans") +
  theme(
    plot.title = element_text(color = "#111111", size = 10.3, face = "bold", hjust = 0.36),
    plot.margin = margin(8, 8, 6, 4)
  )

# Assemble Fig 1 (2x2 layout, clean JAR uppercase A-D labels)
fig1 <- (pA | pB) / (pC | pD) +
  plot_layout(widths = c(1.12, 0.98), heights = c(1.06, 0.94)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 13.5, face = "bold", color = "#111111", family = "sans"))

ggsave(file.path(OUT, "Fig1_PAH_WGCNA_Venn.png"), fig1, width = 12.2, height = 9.8, dpi = 600, bg = "white")
ggsave(file.path(OUT, "Fig1_PAH_WGCNA_Venn.pdf"), fig1, width = 12.2, height = 9.8, device = cairo_pdf, bg = "white")
cat("[OK] Saved Fig1_PAH_WGCNA_Venn.png/.pdf\n")
