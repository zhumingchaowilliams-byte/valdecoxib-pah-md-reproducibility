# ==============================================================================
# Fig 5 (FULL PUBLICATION SUITE) — Carbonic Anhydrase MD + 3D Rotation Overlay
#   A. 2AW1 10 ns pilot: REAL frame-by-frame time-series (non-bonded collapse
#      at 0–0.85 ns vs bonded-Zn stability at 0–10 ns)
#   B. Per-residue Cα RMSF (3-rep mean ± SD, termini shaded, catalytic His marked)
#   C. Protein folding compactness Rg (Å) over 100 ns (3-rep mean ± SD ribbons)
#   D. 100 ns organic heavy-atom ligand RMSD (val_ca2 uses lig3.xvg!)
#   E. 2D Conformational Free-Energy Landscapes (310 K, 30,003 frames each)
#   F. PyMOL 3D dual-conformation overlay: Val–CA12 r3 0 ns vs 79 ns rotation
# ==============================================================================
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(patchwork)
  library(cowplot)
  library(png)
  library(grid)
})

BASE  <- "E:/A案_低氧肺血管_方法数据包_20261225"
OUT   <- file.path(BASE, "figures_JAR_v3")
CACHE <- file.path(OUT, "data_cache")
PYMOL <- file.path(OUT, "pymol_renders")

COL_RED  <- "#B83B33"
COL_BLUE <- "#54789C"
COL_OCH  <- "#CE8A39"
COL_TEAL <- "#5B9B96"
COL_GREY <- "#6F7882"

rep_cols <- c("r1" = COL_RED, "r2" = COL_BLUE, "r3" = COL_OCH)
sys_cols <- c("Val-CA12" = COL_RED, "Val-CA2" = COL_BLUE, "Val-CA4" = COL_OCH)

theme_pub <- function(base_size = 8.4) {
  theme_bw(base_size = base_size, base_family = "sans") +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(color = "#111111", fill = NA, linewidth = 0.62),
      strip.background = element_rect(fill = "#F4F4F4", color = "#111111", linewidth = 0.58),
      strip.text = element_text(size = base_size - 0.2, face = "bold", color = "#111111"),
      axis.text = element_text(color = "#111111", size = base_size - 0.8),
      axis.title = element_text(color = "#111111", size = base_size - 0.1),
      axis.ticks = element_line(color = "#111111", linewidth = 0.45),
      plot.title = element_text(color = "#111111", size = base_size + 0.9, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(color = "#444444", size = base_size - 1.3, hjust = 0.5, margin = margin(b = 2)),
      legend.background = element_blank(),
      legend.key = element_blank(),
      plot.margin = margin(5, 7, 5, 6)
    )
}

# ------------------------------------------------------------------------------
# Panel A: 2AW1 10 ns Pilot — REAL Frame-by-Frame Time-Series
# ------------------------------------------------------------------------------
pil <- read_tsv(file.path(CACHE, "pilot_2aw1_traces.tsv"), show_col_types = FALSE) %>%
  mutate(
    model = factor(model, levels = c("Non-bonded (0–0.85 ns)", "Bonded-Zn (0–10 ns)")),
    bond  = factor(bond, levels = c("His94 NE2", "His96 NE2", "His119 ND1", "Val N1"))
  )

bond_cols <- c("His94 NE2" = COL_RED, "His96 NE2" = COL_OCH, "His119 ND1" = COL_BLUE, "Val N1" = "#2E2E2E")

pA <- ggplot(pil, aes(x = time_ns, y = dist_A, color = bond)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 1.8, ymax = 2.4, fill = "#E4F0EE", alpha = 0.85) +
  geom_hline(yintercept = c(1.8, 2.4), linetype = "dashed", color = COL_TEAL, linewidth = 0.4) +
  geom_line(linewidth = 0.62, alpha = 0.92) +
  facet_wrap(~model, nrow = 1, scales = "free_x") +
  scale_color_manual(values = bond_cols, name = NULL) +
  coord_cartesian(ylim = c(1.5, 5.75)) +
  labs(
    title = "2AW1 Zn²⁺ Coordination Pilot (Raw Traces)",
    subtitle = "Non-bonded Zn collapses in <0.85 ns · Bonded-Zn holds 100% (10 ns)",
    x = "Simulation time (ns)", y = "Zn²⁺ distance (Å)"
  ) +
  theme_pub(8.2) +
  theme(
    legend.position = "top",
    legend.margin = margin(-2, 0, -4, 0),
    legend.text = element_text(size = 7.0),
    legend.key.width = unit(12, "pt")
  ) +
  guides(color = guide_legend(nrow = 1))

# ------------------------------------------------------------------------------
# Panel B: Per-Residue Cα RMSF (3-rep mean ± SD ribbon, catalytic triad marked)
# ------------------------------------------------------------------------------
rmsf_ca <- read_tsv(file.path(CACHE, "md_extra_rmsf.tsv"), show_col_types = FALSE) %>%
  filter(system %in% c("Val-CA12", "Val-CA2", "Val-CA4")) %>%
  mutate(system = factor(system, levels = c("Val-CA12", "Val-CA2", "Val-CA4"))) %>%
  group_by(system, resid) %>%
  summarise(mean_r = mean(rmsf_A), sd_r = sd(rmsf_A), .groups = "drop")

cat_his <- bind_rows(
  rmsf_ca %>% filter(system %in% c("Val-CA12", "Val-CA2") & resid %in% c(94, 96, 119)),
  rmsf_ca %>% filter(system == "Val-CA4" & resid %in% c(91, 93, 116))
)

pB <- ggplot(rmsf_ca, aes(x = resid, y = mean_r, color = system, fill = system)) +
  annotate("rect", xmin = -Inf, xmax = 20, ymin = -Inf, ymax = Inf, fill = "#EFEFEF", alpha = 0.85) +
  annotate("rect", xmin = 240, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "#EFEFEF", alpha = 0.85) +
  geom_ribbon(aes(ymin = pmax(mean_r - sd_r, 0), ymax = mean_r + sd_r), alpha = 0.18, color = NA) +
  geom_line(linewidth = 0.72) +
  geom_point(data = cat_his, aes(x = resid, y = mean_r, color = system), shape = 17, size = 1.8, show.legend = FALSE) +
  scale_color_manual(values = sys_cols, name = NULL) +
  scale_fill_manual(values = sys_cols, name = NULL) +
  annotate("text", x = 108, y = 0.15, label = "▲ Catalytic His triad (<0.8 Å)", size = 2.05, color = "#333333", fontface = "bold") +
  annotate("text", x = 250, y = 4.05, label = "Flex.\ntermini", size = 1.9, color = "#666666", lineheight = 0.9) +
  coord_cartesian(ylim = c(0, 4.55)) +
  labs(
    title = "Per-Residue Cα RMSF (100 ns, Mean ± SD)",
    subtitle = "Shaded: N/C termini (<20, >240) driving full-length drift in r3",
    x = "Residue index", y = "RMSF (Å)"
  ) +
  theme_pub(8.2) +
  theme(
    legend.position = "top",
    legend.margin = margin(-2, 0, -4, 0),
    legend.text = element_text(size = 7.2),
    legend.key.width = unit(12, "pt")
  )

# ------------------------------------------------------------------------------
# Panel C: Protein Radius of Gyration Rg (Å) over 100 ns (Mean ± SD ribbon)
# ------------------------------------------------------------------------------
extra_ts <- read_tsv(file.path(CACHE, "md_extra_rg_sasa_hb.tsv"), show_col_types = FALSE) %>%
  filter(system %in% c("Val-CA12", "Val-CA2", "Val-CA4")) %>%
  mutate(system = factor(system, levels = c("Val-CA12", "Val-CA2", "Val-CA4")))

rg_sum <- extra_ts %>%
  group_by(system, time_ns) %>%
  summarise(m = mean(rg_smooth), s = sd(rg_smooth), .groups = "drop")

pC <- ggplot() +
  geom_line(data = extra_ts, aes(x = time_ns, y = rg_smooth, group = interaction(system, rep), color = system),
            linewidth = 0.35, alpha = 0.30) +
  geom_ribbon(data = rg_sum, aes(x = time_ns, ymin = m - s, ymax = m + s, fill = system), alpha = 0.22) +
  geom_line(data = rg_sum, aes(x = time_ns, y = m, color = system), linewidth = 1.0) +
  scale_color_manual(values = sys_cols, name = NULL) +
  scale_fill_manual(values = sys_cols, name = NULL) +
  coord_cartesian(ylim = c(17.4, 18.65)) +
  labs(
    title = "Protein Compactness Rg (100 ns)",
    subtitle = "CA12 18.08 ± 0.15 · CA2 17.83 ± 0.07 · CA4 17.73 ± 0.06 Å",
    x = "Simulation time (ns)", y = expression(italic(R)[g] * " (Å)")
  ) +
  theme_pub(8.2) +
  theme(
    legend.position = "top",
    legend.margin = margin(-2, 0, -4, 0),
    legend.text = element_text(size = 7.2),
    legend.key.width = unit(12, "pt")
  )

# ------------------------------------------------------------------------------
# Panel D: 100 ns Organic Heavy-Atom Ligand RMSD (faint raw + 2.5 ns smooth)
# ------------------------------------------------------------------------------
ca_sm <- read_tsv(file.path(CACHE, "md_ca_smooth.tsv"), show_col_types = FALSE) %>%
  mutate(system = factor(system, levels = c("Val-CA12", "Val-CA2", "Val-CA4")))

panel_notes <- data.frame(
  system = factor(c("Val-CA12", "Val-CA2", "Val-CA4"), levels = c("Val-CA12", "Val-CA2", "Val-CA4")),
  x = c(3, 3, 3), y = c(10.5, 10.5, 10.5),
  txt = c(
    "r1 1.68 · r2 1.95 · r3 3.71 Å\n(C2/C4 FAIL; buried 12.4–17.3/22)",
    "r1 4.23 · r2 2.25 · r3 2.22 Å\n(lig3.xvg; buried 14.5–16.8/22)",
    "r1 1.36 · r2 1.98 · r3 2.03 Å\n(C1–C4 PASS; buried 11.7–13.8/22)"
  )
)

pD <- ggplot(ca_sm, aes(x = time_ns, color = rep)) +
  geom_hline(yintercept = 3.0, linetype = "dashed", color = "#888888", linewidth = 0.42) +
  geom_line(aes(y = lig_raw), linewidth = 0.25, alpha = 0.18) +
  geom_line(aes(y = lig_smooth), linewidth = 1.0, alpha = 0.96) +
  geom_label(data = panel_notes, aes(x = x, y = y, label = txt), inherit.aes = FALSE,
             hjust = 0, vjust = 1, size = 2.05, color = "#222222", fill = "#FFFFFFCC",
             linewidth = 0, lineheight = 1.05) +
  geom_text(data = data.frame(system = factor("Val-CA12", levels = c("Val-CA12", "Val-CA2", "Val-CA4"))),
            aes(x = 67, y = 9.95, label = "r3 rotation\n(69 ns, 9.84 Å)"),
            inherit.aes = FALSE, size = 2.1, color = "#9E651E", fontface = "bold", hjust = 1, vjust = 1) +
  geom_segment(data = data.frame(system = factor("Val-CA12", levels = c("Val-CA12", "Val-CA2", "Val-CA4"))),
               aes(x = 67.5, y = 8.95, xend = 71.5, yend = 8.35), inherit.aes = FALSE,
               arrow = arrow(length = unit(0.13, "cm"), type = "closed"), color = "#9E651E", linewidth = 0.5) +
  facet_wrap(~system, nrow = 1) +
  scale_color_manual(values = rep_cols, name = "Replicate") +
  scale_y_continuous(limits = c(0, 10.9), breaks = seq(0, 10, 2)) +
  labs(
    title = "100 ns Organic Heavy-Atom Ligand RMSD (22 atoms, Zn excluded)",
    subtitle = "Faint: raw 0.2 ns frames · Bold: 2.5 ns rolling mean · Dashed: 3.0 Å reference",
    x = "Simulation time (ns)", y = "Ligand RMSD (Å)"
  ) +
  theme_pub(8.3) +
  theme(
    legend.position = "top",
    legend.margin = margin(-2, 0, -4, 0),
    legend.text = element_text(size = 7.4),
    legend.title = element_text(size = 7.6, face = "bold"),
    legend.key.width = unit(14, "pt")
  )

# ------------------------------------------------------------------------------
# Panel E: 2D Conformational Free-Energy Landscapes (310 K, 30,003 frames each)
# ------------------------------------------------------------------------------
fel <- read_tsv(file.path(CACHE, "md_ca_fel.tsv"), show_col_types = FALSE) %>%
  mutate(system = factor(system, levels = c("Val-CA12", "Val-CA2", "Val-CA4")))
fel_min <- read_tsv(file.path(CACHE, "md_ca_fel_minima.tsv"), show_col_types = FALSE) %>%
  mutate(system = factor(system, levels = c("Val-CA12", "Val-CA2", "Val-CA4")))
fel_pal <- c("#1E354D", "#3A6385", "#6B9B9B", "#BBD4CE", "#F2EFE8")

pE <- ggplot(fel, aes(x = bb_A, y = lig_A, z = dG_kcal)) +
  geom_raster(aes(fill = dG_kcal), interpolate = TRUE) +
  geom_contour(breaks = c(0.5, 1.0, 2.0, 3.0), color = "#111111", linewidth = 0.28, alpha = 0.55) +
  geom_point(data = fel_min, aes(x = min_bb_A, y = min_lig_A), inherit.aes = FALSE,
             shape = 8, size = 2.5, color = "white", stroke = 0.85) +
  facet_wrap(~system, nrow = 1) +
  scale_fill_gradientn(colours = fel_pal, limits = c(0, 4.5), na.value = "#FFFFFF",
                       breaks = seq(0, 4, 1), name = expression(Delta*italic(G)*"\n(kcal/mol)")) +
  coord_cartesian(xlim = c(0.8, 3.15), ylim = c(0.2, 9.8), expand = FALSE) +
  labs(
    title = "2D Free-Energy Landscapes (310 K, 30,003 frames each)",
    subtitle = "White star: global minimum · Contours: 0.5, 1.0, 2.0, 3.0 kcal/mol",
    x = "Backbone Cα RMSD (Å)", y = "Ligand RMSD (Å)"
  ) +
  theme_pub(8.2) +
  theme(
    legend.position = "right",
    legend.key.height = unit(22, "pt"),
    legend.key.width = unit(7.5, "pt"),
    legend.title = element_text(size = 7.0, face = "bold"),
    legend.text = element_text(size = 6.8)
  )

# ------------------------------------------------------------------------------
# Panel F: PyMOL 3D Dual-Conformation Rotation Overlay (Val–CA12 r3 0 vs 79 ns)
# ------------------------------------------------------------------------------
ov_img <- readPNG(file.path(PYMOL, "val_ca12_r3_rotation_overlay_trim.png"))
pF <- ggdraw() +
  draw_label("Val–CA12 r3 Rigid Rotation (3D Overlay)", x = 0.5, y = 0.96, size = 9.0, fontface = "bold", color = "#111111") +
  draw_label("0 ns (blue-purple) → 79 ns (gold, 9.84 Å)", x = 0.5, y = 0.905, size = 7.0, color = "#444444") +
  draw_grob(rectGrob(gp = gpar(col = "#777777", fill = "white", lty = "dashed", lwd = 0.9)),
            x = 0.03, y = 0.08, width = 0.94, height = 0.78) +
  draw_image(ov_img, x = 0.04, y = 0.09, width = 0.92, height = 0.76) +
  draw_label("11/12 polar contacts (70–100 ns): His94/96/119, Glu106, His64, Thr199",
             x = 0.5, y = 0.035, size = 6.4, color = "#333333")

# Assemble Fig 5 (3 super crisp rows!)
row1 <- (pA | pB | pC) + plot_layout(widths = c(1.18, 1.05, 0.92))
row3 <- (pE | wrap_elements(full = pF)) + plot_layout(widths = c(1.58, 0.92))

fig5 <- (row1 / pD / row3) +
  plot_layout(heights = c(0.95, 0.85, 1.05)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 13.5, face = "bold", color = "#111111", family = "sans"))

ggsave(file.path(OUT, "Fig5_MD_CarbonicAnhydrases.png"), fig5, width = 13.8, height = 12.2, dpi = 600, bg = "white")
ggsave(file.path(OUT, "Fig5_MD_CarbonicAnhydrases.pdf"), fig5, width = 13.8, height = 12.2, device = cairo_pdf, bg = "white")
cat("[OK] Saved FULL Fig5_MD_CarbonicAnhydrases.png/.pdf (pilot+RMSF+Rg+RMSD+FEL+3D overlay)\n")
