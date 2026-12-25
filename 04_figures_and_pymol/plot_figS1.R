# ==============================================================================
# Fig S1 (Supplementary Methods Control Figure)
#   A. PBC imaging artifact fix (log10 Y-axis discrete jumps vs -pbc mol)
#   B. Zn²⁺–Water distance violins (4th lock in Eto vs 5th-site artifact in CA4)
#   C. Protein SASA (nm²) across all 5 complexes (15 × 100 ns, mean ± SD)
#   D. Val–PTGS2 50–100 ns GB/PB per-frame trajectories + right marginal KDE
# ==============================================================================
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(patchwork)
})

BASE   <- "E:/A案_低氧肺血管_方法数据包_20261225"
OUT    <- file.path(BASE, "figures_JAR_v3")
CACHE  <- file.path(OUT, "data_cache")
MMPBSA <- file.path(BASE, "02_结果数据/01_环境基因组与靶点筛选_results/mmpbsa_ptgs2")

COL_RED  <- "#B83B33"
COL_BLUE <- "#54789C"
COL_OCH  <- "#CE8A39"
COL_TEAL <- "#5B9B96"

theme_pub <- function(base_size = 8.6) {
  theme_bw(base_size = base_size, base_family = "sans") +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(color = "#111111", fill = NA, linewidth = 0.62),
      axis.text = element_text(color = "#111111", size = base_size - 0.8),
      axis.title = element_text(color = "#111111", size = base_size),
      axis.ticks = element_line(color = "#111111", linewidth = 0.45),
      plot.title = element_text(color = "#111111", size = base_size + 0.9, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(color = "#444444", size = base_size - 1.2, hjust = 0.5, margin = margin(b = 2)),
      legend.background = element_blank(),
      legend.key = element_blank(),
      plot.margin = margin(6, 8, 6, 7)
    )
}

# Panel A: PBC Imaging Artifact Fix
pbc <- read_tsv(file.path(CACHE, "md_eto_r1_pbc.tsv"), show_col_types = FALSE)
pA <- ggplot(pbc, aes(x = time_ns)) +
  geom_hline(yintercept = 10, linetype = "dashed", color = "#777777", linewidth = 0.45) +
  geom_point(aes(y = pmax(lig_raw_A, 0.8), color = "Raw lig.xvg (24.3% >10 Å, max 85.1 Å)"),
             size = 0.52, alpha = 0.48) +
  geom_line(aes(y = pmax(lig_pbc_A, 0.8), color = "-pbc mol -center lig2.xvg (mean 2.80 Å)"),
            linewidth = 0.92, alpha = 0.96) +
  scale_color_manual(values = c(
    "Raw lig.xvg (24.3% >10 Å, max 85.1 Å)" = COL_RED,
    "-pbc mol -center lig2.xvg (mean 2.80 Å)" = COL_BLUE
  ), name = NULL) +
  scale_y_log10(breaks = c(1, 3, 10, 30, 100), limits = c(0.8, 145)) +
  annotate("text", x = 99, y = 11.8, label = "10 Å jump threshold", size = 2.15, color = "#555555", hjust = 1) +
  labs(title = "PBC Imaging Artifact Fix (Eto–CA12 wall r1)",
       subtitle = "Periodic-image jumps eliminated by -pbc mol -center",
       x = "Simulation time (ns)", y = expression("Ligand RMSD (Å, " * log[10] * " scale)")) +
  theme_pub() +
  theme(legend.position = "top", legend.direction = "vertical",
        legend.margin = margin(-2, 0, -4, 0), legend.text = element_text(size = 7.2)) +
  guides(color = guide_legend(override.aes = list(size = 2.3, alpha = 1)))

# Panel B: Zn²⁺–Water Violins
eto_sm <- read_tsv(file.path(CACHE, "md_eto_smooth.tsv"), show_col_types = FALSE)
ca4w <- read_tsv(file.path(CACHE, "md_ca4_zn_water.tsv"), show_col_types = FALSE) %>%
  transmute(grp = paste0("CA4\n", rep), sys = "Val–CA4 (5th site)", zn_wat_A)
etow <- eto_sm %>% filter(system == "Eto-CA12_wall") %>%
  transmute(grp = paste0("Eto\n", rep), sys = "Eto–CA12 (4th site)", zn_wat_A = zn_wat_raw)
wat_all <- bind_rows(etow, ca4w) %>%
  mutate(grp = factor(grp, levels = c("Eto\nr1", "Eto\nr2", "Eto\nr3", "CA4\nr1", "CA4\nr2", "CA4\nr3")))
wat_means <- data.frame(
  grp = factor(c("Eto\nr1", "Eto\nr2", "Eto\nr3", "CA4\nr1", "CA4\nr2", "CA4\nr3"),
               levels = c("Eto\nr1", "Eto\nr2", "Eto\nr3", "CA4\nr1", "CA4\nr2", "CA4\nr3")),
  m = c(1.86, 1.86, 1.86, 1.90, 1.95, 2.64),
  y_lbl = c(2.52, 2.52, 2.52, 2.52, 2.52, 4.46)
)
pB <- ggplot(wat_all, aes(x = grp, y = zn_wat_A, fill = sys)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 1.8, ymax = 2.4, fill = "#E4F0EE", alpha = 0.78) +
  geom_hline(yintercept = 2.4, linetype = "dashed", color = COL_TEAL, linewidth = 0.45) +
  geom_violin(trim = TRUE, alpha = 0.52, color = "#333333", linewidth = 0.35, width = 0.80, scale = "width") +
  geom_boxplot(width = 0.16, outlier.shape = NA, fill = "white", color = "#111111", linewidth = 0.38) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 2.2, fill = "#111111", color = "white", stroke = 0.35) +
  geom_text(data = wat_means, aes(x = grp, y = y_lbl, label = sprintf("%.2f", m)),
            inherit.aes = FALSE, size = 2.3, color = "#111111", fontface = "bold") +
  annotate("text", x = 6.0, y = 4.92, label = "55.5% ≤2.6 Å\n(artifact)",
           size = 2.1, color = "#9E651E", fontface = "bold", lineheight = 0.94) +
  scale_fill_manual(values = c("Eto–CA12 (4th site)" = COL_BLUE, "Val–CA4 (5th site)" = COL_OCH), name = NULL) +
  coord_cartesian(ylim = c(1.65, 5.20)) +
  labs(title = "Zn²⁺–Water Distance (4th Lock vs 5th-Site Artifact)",
       x = NULL, y = "Nearest Zn²⁺–Water O (Å)") +
  theme_pub() +
  theme(axis.text.x = element_text(face = "bold", size = 8.0),
        legend.position = "top", legend.margin = margin(0, 0, -4, 0), legend.text = element_text(size = 7.4))

# Panel C: Protein SASA across all 5 complexes (15 × 100 ns)
extra_ts <- read_tsv(file.path(CACHE, "md_extra_rg_sasa_hb.tsv"), show_col_types = FALSE) %>%
  mutate(system = factor(system, levels = c("Val-CA12", "Val-CA2", "Val-CA4", "Eto-CA12 wall", "Val-PTGS2")))
sa_sum <- extra_ts %>%
  group_by(system, time_ns) %>%
  summarise(m = mean(sasa_smooth), s = sd(sasa_smooth), .groups = "drop")

sasa_cols <- c("Val-CA12" = COL_RED, "Val-CA2" = COL_BLUE, "Val-CA4" = COL_OCH,
               "Eto-CA12 wall" = COL_TEAL, "Val-PTGS2" = "#4A5568")

pC <- ggplot() +
  geom_ribbon(data = sa_sum, aes(x = time_ns, ymin = m - s, ymax = m + s, fill = system), alpha = 0.22) +
  geom_line(data = sa_sum, aes(x = time_ns, y = m, color = system), linewidth = 0.95) +
  scale_color_manual(values = sasa_cols, name = NULL) +
  scale_fill_manual(values = sasa_cols, name = NULL) +
  labs(title = "Solvent-Accessible Surface Area (SASA, 15 × 100 ns)",
       subtitle = "PTGS2 ~248 nm² (551 res) · CA isoforms 126–129 nm² (249–260 res)",
       x = "Simulation time (ns)", y = expression("Protein SASA (nm"^2*")")) +
  theme_pub() +
  theme(legend.position = "top", legend.margin = margin(-2, 0, -4, 0),
        legend.text = element_text(size = 7.1), legend.key.width = unit(11, "pt")) +
  guides(color = guide_legend(nrow = 2), fill = guide_legend(nrow = 2))

# Panel D: Val–PTGS2 50–100 ns GB/PB Mean ± SD + Right Marginal KDE
mmf <- read_tsv(file.path(MMPBSA, "mmpbsa_frames.tsv"), show_col_types = FALSE) %>%
  pivot_longer(cols = c(GB_dTOTAL, PB_dTOTAL), names_to = "method", values_to = "dH") %>%
  mutate(method = factor(ifelse(method == "GB_dTOTAL", "MM-GBSA (−41.51 ± 3.25)", "MM-PBSA (−5.12 ± 3.94)"),
                         levels = c("MM-GBSA (−41.51 ± 3.25)", "MM-PBSA (−5.12 ± 3.94)")),
         rep_f = factor(rep))
mmf_sum <- mmf %>% group_by(method, time_ns) %>% summarise(mean_dH = mean(dH), sd_dH = sd(dH), .groups = "drop")
mm_cols <- c("MM-GBSA (−41.51 ± 3.25)" = COL_RED, "MM-PBSA (−5.12 ± 3.94)" = COL_BLUE)

pD_main <- ggplot() +
  geom_hline(yintercept = 0, color = "#777777", linewidth = 0.42, linetype = "dotted") +
  geom_line(data = mmf, aes(x = time_ns, y = dH, group = interaction(method, rep_f), color = method),
            linewidth = 0.40, alpha = 0.30) +
  geom_ribbon(data = mmf_sum, aes(x = time_ns, ymin = mean_dH - sd_dH, ymax = mean_dH + sd_dH, fill = method),
              alpha = 0.22, color = NA) +
  geom_line(data = mmf_sum, aes(x = time_ns, y = mean_dH, color = method), linewidth = 1.15) +
  scale_color_manual(values = mm_cols, name = NULL) + scale_fill_manual(values = mm_cols, name = NULL) +
  coord_cartesian(ylim = c(-56, 14)) +
  labs(title = "Val–PTGS2 Enthalpy Trajectories (50–100 ns, n=153)",
       subtitle = "Bold: 3-rep mean · Band: ± inter-rep SD · Faint: r1–r3",
       x = "Simulation time (ns)", y = expression(Delta * italic(H) * " (kcal/mol)")) +
  theme_pub() +
  theme(legend.position = "top", legend.margin = margin(-2, 0, -4, 0),
        legend.text = element_text(size = 7.2), plot.margin = margin(6, 1, 6, 7))

pD_marg <- ggplot(mmf, aes(y = dH, color = method, fill = method)) +
  geom_hline(yintercept = 0, color = "#777777", linewidth = 0.42, linetype = "dotted") +
  geom_density(alpha = 0.28, linewidth = 0.65) +
  scale_color_manual(values = mm_cols) + scale_fill_manual(values = mm_cols) +
  coord_cartesian(ylim = c(-56, 14)) +
  theme_void() + theme(legend.position = "none", plot.margin = margin(34, 4, 26, 0))

pD <- wrap_elements(full = (pD_main | pD_marg) + plot_layout(widths = c(4.6, 1.0)))

figS1 <- (pA | pB) / (pC | pD) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 13.5, face = "bold", color = "#111111", family = "sans"))

ggsave(file.path(OUT, "FigS1_MD_Method_Controls.png"), figS1, width = 12.8, height = 9.4, dpi = 600, bg = "white")
ggsave(file.path(OUT, "FigS1_MD_Method_Controls.pdf"), figS1, width = 12.8, height = 9.4, device = cairo_pdf, bg = "white")
cat("[OK] Saved FigS1_MD_Method_Controls.png/.pdf\n")
