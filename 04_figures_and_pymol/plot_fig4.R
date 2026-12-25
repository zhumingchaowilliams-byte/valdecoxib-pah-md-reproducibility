# ==============================================================================
# Fig 4 (COMPLETE JAR Fig 6 CLONE) — 3D PyMOL Protein–Ligand Binding Modes
# & Redocking Dual-Criterion Audit
#   A–D: Real PyMOL 3.1.0 ray-traced overview (left) + dashed-border pocket
#        zoom inset (right), exact clone of JAR (2026) Fig 6!
#   E:   4-target 3-seed redocking reproducibility (bar + dots)
#   F:   27-mode Vina CA pose audit (RMSD vs N–Zn²⁺ distance)
# ==============================================================================
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(patchwork)
  library(cowplot)
  library(png)
  library(grid)
  library(ggrepel)
})

BASE   <- "E:/A案_低氧肺血管_方法数据包_20261225"
OUT    <- file.path(BASE, "figures_JAR_v3")
PYMOL  <- file.path(OUT, "pymol_renders")
DOCK   <- file.path(BASE, "02_结果数据/01_环境基因组与靶点筛选_results/dock_validate/validation_dock")

COL_RED  <- "#B83B33"
COL_BLUE <- "#54789C"
COL_OCH  <- "#CE8A39"
COL_TEAL <- "#5B9B96"

theme_jar_bw <- function(base_size = 8.8) {
  theme_bw(base_size = base_size, base_family = "sans") +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(color = "#111111", fill = NA, linewidth = 0.62),
      axis.text = element_text(color = "#111111", size = base_size - 0.8),
      axis.title = element_text(color = "#111111", size = base_size),
      axis.ticks = element_line(color = "#111111", linewidth = 0.48),
      plot.title = element_text(color = "#111111", size = base_size + 1.0, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(color = "#444444", size = base_size - 1.3, hjust = 0.5, margin = margin(b = 2)),
      plot.margin = margin(6, 8, 6, 8)
    )
}

make_jar_fig6_panel <- function(tag, title_str) {
  ov_p <- file.path(PYMOL, paste0(tag, "_overview_trim.png"))
  zm_p <- file.path(PYMOL, paste0(tag, "_zoom_trim.png"))
  ov <- readPNG(ov_p)
  zm <- readPNG(zm_p)
  ggdraw() +
    # Left overview protein + translucent surface
    draw_image(ov, x = 0.005, y = 0.12, width = 0.455, height = 0.84) +
    # Subtle dashed zoom connectors matching JAR Fig 6
    draw_grob(segmentsGrob(x0 = 0.30, y0 = 0.61, x1 = 0.495, y1 = 0.94,
                           gp = gpar(col = "#888888", lty = "dashed", lwd = 0.75))) +
    draw_grob(segmentsGrob(x0 = 0.30, y0 = 0.45, x1 = 0.495, y1 = 0.13,
                           gp = gpar(col = "#888888", lty = "dashed", lwd = 0.75))) +
    # Right dashed-border pocket zoom box
    draw_grob(rectGrob(gp = gpar(col = "#777777", fill = "white", lty = "dashed", lwd = 1.0)),
              x = 0.495, y = 0.12, width = 0.495, height = 0.84) +
    draw_image(zm, x = 0.503, y = 0.13, width = 0.479, height = 0.82) +
    # Centered bottom title matching JAR Fig 6
    draw_label(title_str, x = 0.50, y = 0.048, size = 9.2, fontface = "bold", color = "#111111")
}

pA <- make_jar_fig6_panel("val_ca12",  "Valdecoxib–CA12 (6QNL, r1 100 ns)")
pB <- make_jar_fig6_panel("val_ca2",   "Valdecoxib–CA2 (2AW1, r1 100 ns)")
pC <- make_jar_fig6_panel("val_ca4",   "Valdecoxib–CA4 (3FW3, r1 100 ns)")
pD <- make_jar_fig6_panel("val_ptgs2", "Valdecoxib–PTGS2 (5IKQ, r1 100 ns)")

# ------------------------------------------------------------------------------
# Panel E: 4-Target 3-Seed Redocking Audit
# ------------------------------------------------------------------------------
reps <- read_tsv(file.path(DOCK, "redock_replicates.tsv"), show_col_types = FALSE) %>%
  mutate(
    target = factor(paste0(gene, " (", ligand_comp_id, ")"),
                    levels = c("PTGS2 (JMS)", "CA4 (ETS)", "CA12 (J92)", "CA2 (AZM)")),
    rmsd_pass = rmsd_A <= 2.0
  )

mode1_note <- data.frame(
  target = factor(c("PTGS2 (JMS)", "CA4 (ETS)", "CA12 (J92)", "CA2 (AZM)"),
                  levels = c("PTGS2 (JMS)", "CA4 (ETS)", "CA12 (J92)", "CA2 (AZM)")),
  y_pos  = c(1.22, 2.22, 3.85, 5.72),
  txt    = c("3/3 pass\n(no Zn)", "RMSD pass;\nN–Zn 2.85 Å FAIL", "0/3 pass\n(N–Zn 2.25 Å)", "0/3 pass\n(N–Zn 2.72 Å)")
)

pE <- ggplot(reps, aes(x = target, y = rmsd_A)) +
  geom_hline(yintercept = 2.0, linetype = "dashed", color = COL_RED, linewidth = 0.55) +
  stat_summary(fun = mean, geom = "col", width = 0.52,
               fill = c("#D9EAE8", "#FDF0DE", "#F2DFE0", "#F2DFE0"),
               color = "#222222", linewidth = 0.45) +
  geom_point(aes(fill = rmsd_pass), shape = 21, size = 2.9, color = "#111111", stroke = 0.5,
             position = position_jitter(width = 0.08, seed = 42)) +
  geom_text(data = mode1_note, aes(x = target, y = y_pos, label = txt),
            size = 2.25, color = "#222222", lineheight = 1.0, vjust = 0) +
  scale_fill_manual(values = c("TRUE" = COL_TEAL, "FALSE" = COL_RED),
                    labels = c("TRUE" = "RMSD ≤2.0 Å", "FALSE" = "RMSD >2.0 Å"), name = NULL) +
  scale_y_continuous(limits = c(0, 6.7), expand = expansion(mult = c(0, 0.02))) +
  annotate("text", x = 4.46, y = 2.15, label = "2.0 Å cutoff", size = 2.2, color = COL_RED, hjust = 1) +
  labs(title = "Redocking Reproducibility (3 Seeds)", x = NULL, y = "Heavy-atom RMSD (Å)") +
  theme_classic(base_size = 8.8) +
  theme(
    axis.line = element_line(color = "#111111", linewidth = 0.6),
    axis.text.x = element_text(angle = 10, hjust = 0.5, size = 7.9, face = "bold", color = "#111111"),
    axis.text.y = element_text(size = 8.0, color = "#111111"),
    plot.title = element_text(size = 9.8, face = "bold", hjust = 0.5),
    legend.position = c(0.24, 0.88),
    legend.background = element_blank(),
    legend.text = element_text(size = 7.4),
    legend.key.size = unit(9, "pt")
  )

# ------------------------------------------------------------------------------
# Panel F: 27-Mode Vina CA Pose Audit
# ------------------------------------------------------------------------------
pa <- read_tsv(file.path(DOCK, "pose_audit.tsv"), show_col_types = FALSE) %>%
  mutate(
    gene = factor(gene, levels = c("CA12", "CA2", "CA4")),
    dual = factor(dual_criterion, levels = c("PASS", "FAIL"))
  )

lbl_f <- pa %>%
  filter(dual_criterion == "PASS" | (gene == "CA4" & model == 1) |
           (gene == "CA12" & model == 1) | (gene == "CA2" & model == 1)) %>%
  mutate(lbl = paste0(gene, " m", model))

pF <- ggplot(pa, aes(x = zn_n_A, y = rmsd_A, color = gene, shape = dual)) +
  annotate("rect", xmin = 1.8, xmax = 2.4, ymin = 0, ymax = 2.0,
           fill = "#E4F0EE", alpha = 0.75, color = COL_TEAL, linetype = "dashed", linewidth = 0.45) +
  geom_hline(yintercept = 2.0, linetype = "dashed", color = "#777777", linewidth = 0.4) +
  geom_vline(xintercept = c(1.8, 2.4), linetype = "dashed", color = "#777777", linewidth = 0.4) +
  geom_point(size = 2.7, alpha = 0.90) +
  geom_text_repel(
    data = lbl_f, aes(label = lbl),
    color = "#111111", size = 2.35, fontface = "bold",
    box.padding = 0.32, point.padding = 0.22,
    segment.color = "#555555", segment.size = 0.3,
    seed = 9, max.overlaps = 15
  ) +
  scale_color_manual(values = c("CA12" = COL_RED, "CA2" = COL_BLUE, "CA4" = COL_OCH), name = "Target") +
  scale_shape_manual(values = c("PASS" = 16, "FAIL" = 1), name = "Dual criterion") +
  annotate("text", x = 2.1, y = 0.35, label = "Dual\nPASS", size = 2.2, fontface = "bold",
           color = "#376B67", lineheight = 0.92) +
  labs(
    title = "27-Mode CA Pose Audit (Vina)",
    subtitle = "Only CA12 modes 2 & 4 pass both RMSD and N–Zn cutoffs",
    x = "Sulfonamide N–Zn²⁺ distance (Å)", y = "Heavy-atom RMSD (Å)"
  ) +
  coord_cartesian(xlim = c(1.7, 8.1), ylim = c(0, 6.9)) +
  theme_jar_bw(8.8) +
  theme(
    legend.position = "right",
    legend.key.size = unit(10, "pt"),
    legend.text = element_text(size = 7.3),
    legend.title = element_text(size = 7.6, face = "bold")
  )

# Assemble Fig 4 (3 crisp rows)
fig4 <- (wrap_elements(full = pA) | wrap_elements(full = pB)) /
        (wrap_elements(full = pC) | wrap_elements(full = pD)) /
        (pE | pF) +
  plot_layout(heights = c(0.95, 0.95, 0.98)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 13.5, face = "bold", color = "#111111", family = "sans"))

ggsave(file.path(OUT, "Fig4_Structure_Redocking.png"), fig4, width = 13.2, height = 11.4, dpi = 600, bg = "white")
ggsave(file.path(OUT, "Fig4_Structure_Redocking.pdf"), fig4, width = 13.2, height = 11.4, device = cairo_pdf, bg = "white")
cat("[OK] Saved COMPLETE 3D PyMOL Fig4_Structure_Redocking.png/.pdf\n")
