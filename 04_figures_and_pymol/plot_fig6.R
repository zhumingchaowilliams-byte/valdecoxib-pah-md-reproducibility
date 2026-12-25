# ==============================================================================
# Fig 6 (FULL PUBLICATION SUITE) — Eto Controls, H-Bonds, PTGS2 & DECOMP
#   A. Eto–CA12 unrestrained 20 ns vs LJ wall (smoothed + right marginal KDE)
#   B. Protein–ligand H-bond occupancy stacked bars across all 5 complexes
#   C. Val–PTGS2 (5IKQ, net charge +1) 100 ns Cα & ligand RMSD (2 facets)
#   D. Val–PTGS2 per-residue Cα RMSF (1–551, key pocket residues highlighted)
#   E. Val–PTGS2 MM-GBSA vs MM-PBSA energy decomposition (Prism bars + labels)
#   F. Val–PTGS2 Top 12 key pocket residue MM-GBSA decomposition (stacked bars)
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

COL_RED  <- "#B83B33"
COL_BLUE <- "#54789C"
COL_OCH  <- "#CE8A39"
COL_TEAL <- "#5B9B96"
COL_GREY <- "#8C8C8C"
rep_cols <- c("r1" = COL_RED, "r2" = COL_BLUE, "r3" = COL_OCH)

theme_pub <- function(base_size = 8.4) {
  theme_bw(base_size = base_size, base_family = "sans") +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(color = "#111111", fill = NA, linewidth = 0.62),
      strip.background = element_rect(fill = "#F4F4F4", color = "#111111", linewidth = 0.58),
      strip.text = element_text(size = base_size - 0.3, face = "bold", color = "#111111"),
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

# ------------------------------------------------------------------------------
# Panel A: Eto–CA12 Unrestrained vs LJ Repulsive Core + Right Marginal KDE
# ------------------------------------------------------------------------------
eto_sm <- read_tsv(file.path(CACHE, "md_eto_smooth.tsv"), show_col_types = FALSE) %>%
  mutate(series = ifelse(system == "Eto-CA12_nowall", "No-wall 20 ns", paste0("Wall ", rep)))
eto_cols <- c("No-wall 20 ns" = "#2B2B2B", "Wall r1" = COL_RED, "Wall r2" = COL_BLUE, "Wall r3" = COL_OCH)

pA_main <- ggplot(eto_sm, aes(x = time_ns, color = series)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 1.8, ymax = 2.4, fill = "#E4F0EE", alpha = 0.78) +
  geom_hline(yintercept = 4.0, linetype = "dashed", color = "#777777", linewidth = 0.45) +
  geom_line(aes(y = zn_o1_raw), linewidth = 0.28, alpha = 0.20) +
  geom_line(aes(y = zn_o1_smooth), linewidth = 1.05, alpha = 0.96) +
  scale_color_manual(values = eto_cols, name = NULL) +
  annotate("text", x = 23, y = 2.02, label = "Unrestrained 20 ns\nZn–O1: 1.93 ± 0.07 Å",
           size = 2.1, color = "#222222", hjust = 0, vjust = 0.5, lineheight = 0.96) +
  annotate("text", x = 58, y = 4.30, label = "LJ repulsive core (σ=0.40 nm, ε=0.09 kJ/mol)",
           size = 2.05, color = "#555555", hjust = 0.5, vjust = 0) +
  coord_cartesian(ylim = c(1.55, 6.85)) +
  labs(title = "Eto–CA12: Unrestrained vs LJ Repulsive Core",
       x = "Simulation time (ns)", y = "Zn²⁺–O1 (sulfone) distance (Å)") +
  theme_pub(8.3) +
  theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0),
        legend.text = element_text(size = 7.0), legend.key.width = unit(11, "pt"),
        plot.margin = margin(5, 1, 5, 6)) +
  guides(color = guide_legend(nrow = 1))

pA_marg <- ggplot(eto_sm, aes(y = zn_o1_raw, color = series, fill = series)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 1.8, ymax = 2.4, fill = "#E4F0EE", alpha = 0.78) +
  geom_hline(yintercept = 4.0, linetype = "dashed", color = "#777777", linewidth = 0.45) +
  geom_density(alpha = 0.22, linewidth = 0.65) +
  scale_color_manual(values = eto_cols) + scale_fill_manual(values = eto_cols) +
  coord_cartesian(ylim = c(1.55, 6.85)) +
  theme_void() + theme(legend.position = "none", plot.margin = margin(28, 4, 24, 0))

pA <- wrap_elements(full = (pA_main | pA_marg) + plot_layout(widths = c(4.6, 1.0)))

# ------------------------------------------------------------------------------
# Panel B: Protein–Ligand H-Bond Occupancy Across All 5 Complexes (30,003 frames)
# ------------------------------------------------------------------------------
hb_freq <- read_tsv(file.path(CACHE, "md_extra_hbond_freq.tsv"), show_col_types = FALSE) %>%
  mutate(
    system = factor(system, levels = c("Val-CA12", "Val-CA2", "Val-CA4", "Val-PTGS2", "Eto-CA12 wall")),
    hb_bin = factor(hb_bin, levels = c("≥3", "2", "1", "0"))
  )
hb_sum <- read_tsv(file.path(CACHE, "md_extra_summary.tsv"), show_col_types = FALSE) %>%
  mutate(system = factor(system, levels = c("Val-CA12", "Val-CA2", "Val-CA4", "Val-PTGS2", "Eto-CA12 wall")))

hb_cols <- c("0" = "#DCE3E9", "1" = "#8FAAC2", "2" = "#CE8A39", "≥3" = "#B83B33")

pB <- ggplot(hb_freq, aes(x = system, y = pct, fill = hb_bin)) +
  geom_col(width = 0.62, color = "#222222", linewidth = 0.35) +
  geom_text(data = hb_sum, aes(x = system, y = 103.5, label = sprintf("%.2f±%.2f", hb_mean, hb_sd)),
            inherit.aes = FALSE, size = 2.15, fontface = "bold", color = "#111111") +
  scale_fill_manual(values = hb_cols, name = "H-bonds\nper frame") +
  scale_y_continuous(limits = c(0, 111), breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0))) +
  labs(
    title = "Protein–Ligand H-Bond Occupancy (15 × 100 ns)",
    subtitle = "Labels show mean ± SD H-bonds/frame · Etoricoxib has >2× fewer than Val–CA12",
    x = NULL, y = "Fraction of frames (%)"
  ) +
  theme_classic(base_size = 8.3) +
  theme(
    axis.line = element_line(color = "#111111", linewidth = 0.58),
    axis.text.x = element_text(size = 7.4, face = "bold", color = "#111111", angle = 10, hjust = 0.5),
    plot.title = element_text(size = 9.2, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 6.7, color = "#444444", hjust = 0.5, margin = margin(b = 2)),
    legend.position = "right",
    legend.key.size = unit(9, "pt"),
    legend.text = element_text(size = 7.1),
    legend.title = element_text(size = 7.1, face = "bold")
  )

# ------------------------------------------------------------------------------
# Panel C: Val–PTGS2 (5IKQ, net charge +1) 100 ns Cα & Ligand RMSD
# ------------------------------------------------------------------------------
ptg_sm <- read_tsv(file.path(CACHE, "md_ptgs2_smooth.tsv"), show_col_types = FALSE)
ptg_long <- bind_rows(
  ptg_sm %>% transmute(rep, time_ns, raw = bb_raw, sm = bb_smooth, metric = "Backbone Cα (C2 PASS: 3/3 · Rg 24.31±0.11 Å)"),
  ptg_sm %>% transmute(rep, time_ns, raw = lig_raw, sm = lig_smooth, metric = "Ligand (C4 FAIL: spread 1.12 Å · 20.3–21.5/22 buried)")
) %>%
  mutate(metric = factor(metric, levels = c(
    "Backbone Cα (C2 PASS: 3/3 · Rg 24.31±0.11 Å)",
    "Ligand (C4 FAIL: spread 1.12 Å · 20.3–21.5/22 buried)"
  )))

pC <- ggplot(ptg_long, aes(x = time_ns, color = rep)) +
  geom_line(aes(y = raw), linewidth = 0.25, alpha = 0.18) +
  geom_line(aes(y = sm), linewidth = 1.0, alpha = 0.96) +
  facet_wrap(~metric, ncol = 1, scales = "free_y") +
  scale_color_manual(values = rep_cols, name = "Replicate") +
  labs(title = "Val–PTGS2 (5IKQ, net charge +1) 100 ns RMSD",
       x = "Simulation time (ns)", y = "RMSD (Å)") +
  theme_pub(8.2) +
  theme(legend.position = "top", legend.margin = margin(-2, 0, -4, 0),
        legend.text = element_text(size = 7.2), legend.title = element_text(size = 7.4, face = "bold"),
        legend.key.width = unit(12, "pt"))

# ------------------------------------------------------------------------------
# Panel D: Val–PTGS2 Per-Residue Cα RMSF (1–551, pocket anchors highlighted)
# ------------------------------------------------------------------------------
rmsf_ptg <- read_tsv(file.path(CACHE, "md_extra_rmsf.tsv"), show_col_types = FALSE) %>%
  filter(system == "Val-PTGS2") %>%
  group_by(resid) %>%
  summarise(mean_r = mean(rmsf_A), sd_r = sd(rmsf_A), .groups = "drop")

key_res <- c(57, 317, 320, 321, 323, 481, 486, 491, 495)
key_pts <- rmsf_ptg %>% filter(resid %in% key_res)

pD <- ggplot(rmsf_ptg, aes(x = resid, y = mean_r)) +
  geom_ribbon(aes(ymin = pmax(mean_r - sd_r, 0), ymax = mean_r + sd_r), fill = COL_BLUE, alpha = 0.22) +
  geom_line(color = COL_BLUE, linewidth = 0.65) +
  geom_point(data = key_pts, aes(x = resid, y = mean_r), color = COL_RED, size = 1.9) +
  annotate("text", x = 320, y = 4.55, label = "Active-site channel (red dots):\nHis57, Val317, Leu320, Ser321, Tyr323,\nArg481, Phe486, Val491, Ala495 (<1.0 Å)",
           size = 2.0, color = COL_RED, fontface = "bold", lineheight = 1.0, hjust = 0.5, vjust = 1) +
  coord_cartesian(ylim = c(0, 4.9)) +
  labs(title = "Val–PTGS2 Per-Residue Cα RMSF (Mean ± SD)",
       subtitle = "Catalytic pocket remains highly rigid across all 3 replicates",
       x = "Residue index", y = "RMSF (Å)") +
  theme_pub(8.3)

# ------------------------------------------------------------------------------
# Panel E: Prism-Style GB vs PB Energy Component Decomposition + Value Labels
# ------------------------------------------------------------------------------
mc <- read_tsv(file.path(CACHE, "mmpbsa_components.tsv"), show_col_types = FALSE) %>%
  filter(term %in% c("VDW", "EEL", "Polar Solv", "Nonpolar Solv", "Total dH")) %>%
  mutate(term = factor(term, levels = c("VDW", "EEL", "Polar Solv", "Nonpolar Solv", "Total dH")),
         method = factor(method, levels = c("MM-GBSA", "MM-PBSA")))

mc_sum <- mc %>%
  group_by(method, term) %>%
  summarise(mean_val = mean(mean_kcal), sd_val = sd(mean_kcal), .groups = "drop") %>%
  mutate(lbl_y = ifelse(mean_val >= 0, mean_val + sd_val + 4.5, mean_val - sd_val - 4.5),
         lbl = sprintf("%+.1f", mean_val))

pE <- ggplot(mc_sum, aes(x = term, y = mean_val, fill = method)) +
  geom_hline(yintercept = 0, color = "#111111", linewidth = 0.55) +
  geom_col(position = position_dodge(width = 0.76), width = 0.68, color = "#222222", linewidth = 0.35) +
  geom_errorbar(aes(ymin = mean_val - sd_val, ymax = mean_val + sd_val),
                position = position_dodge(width = 0.76), width = 0.22, linewidth = 0.45, color = "#111111") +
  geom_point(data = mc, aes(x = term, y = mean_kcal, group = method),
             position = position_jitterdodge(dodge.width = 0.76, jitter.width = 0.12, seed = 42),
             size = 1.6, shape = 21, fill = "white", color = "#111111", stroke = 0.45) +
  geom_text(aes(y = lbl_y, label = lbl), position = position_dodge(width = 0.76),
            size = 2.05, color = "#111111", fontface = "bold") +
  scale_fill_manual(values = c("MM-GBSA" = COL_RED, "MM-PBSA" = COL_BLUE), name = NULL) +
  scale_y_continuous(limits = c(-55, 60), breaks = seq(-50, 50, 25)) +
  labs(title = "Val–PTGS2 MM-GBSA vs MM-PBSA (Enthalpy-Only)",
       subtitle = "50–100 ns (153 frames) · PB nonpolar (+18.3) = ENPOLAR (−32.0) + EDISPER (+50.3)",
       x = NULL, y = "Mean ± inter-rep SD (kcal/mol)") +
  theme_classic(base_size = 8.3) +
  theme(axis.line = element_line(color = "#111111", linewidth = 0.58),
        axis.text.x = element_text(size = 7.6, face = "bold", color = "#111111"),
        plot.title = element_text(size = 9.2, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 6.7, color = "#444444", hjust = 0.5, margin = margin(b = 2)),
        legend.position = "top", legend.margin = margin(-2, 0, -4, 0),
        legend.text = element_text(size = 7.5), legend.key.size = unit(9, "pt"))

# ------------------------------------------------------------------------------
# Panel F: Val–PTGS2 Top 12 Key Pocket Residue MM-GBSA Decomposition (idecomp=2)
# ------------------------------------------------------------------------------
gb_dec <- read_tsv(file.path(CACHE, "ptgs2_decomp_gb.tsv"), show_col_types = FALSE)

dec_sum <- gb_dec %>%
  group_by(residue, resnum) %>%
  summarise(
    n_rep = n(),
    vdw = mean(vdw), eel = mean(eel), polar = mean(polar), nonpolar = mean(nonpolar),
    total_m = mean(total), total_sd = ifelse(n() > 1, sd(total), 0),
    .groups = "drop"
  ) %>%
  filter(n_rep == 3) %>%
  arrange(total_m) %>%
  slice_head(n = 12)

res_ord <- rev(dec_sum$residue)
dec_comp <- dec_sum %>%
  select(residue, vdw, eel, polar, nonpolar) %>%
  pivot_longer(cols = c(vdw, eel, polar, nonpolar), names_to = "term", values_to = "kcal") %>%
  mutate(
    residue = factor(residue, levels = res_ord),
    term = factor(term, levels = c("vdw", "eel", "polar", "nonpolar"),
                  labels = c("VDW", "EEL", "Polar Solv", "Nonpolar"))
  )

dec_tot <- dec_sum %>% mutate(residue = factor(residue, levels = res_ord))

pF <- ggplot() +
  geom_vline(xintercept = 0, color = "#111111", linewidth = 0.55) +
  geom_col(data = dec_comp, aes(x = kcal, y = residue, fill = term),
           width = 0.68, color = "white", linewidth = 0.25, alpha = 0.90) +
  geom_errorbar(data = dec_tot, aes(y = residue, xmin = total_m - total_sd, xmax = total_m + total_sd),
                width = 0.24, color = "#111111", linewidth = 0.48) +
  geom_point(data = dec_tot, aes(x = total_m, y = residue, shape = "Total ΔH ± SD"),
             size = 2.3, fill = "#111111", color = "white", stroke = 0.35) +
  geom_text(data = dec_tot, aes(x = -6.75, y = residue, label = sprintf("%.2f", total_m)),
            size = 2.05, fontface = "bold", color = "#111111", hjust = 0) +
  scale_fill_manual(values = c("VDW" = COL_BLUE, "EEL" = COL_RED, "Polar Solv" = COL_OCH, "Nonpolar" = COL_TEAL), name = NULL) +
  scale_shape_manual(values = c("Total ΔH ± SD" = 23), name = NULL) +
  coord_cartesian(xlim = c(-6.9, 4.1)) +
  labs(
    title = "Top 12 Pocket Residues: MM-GBSA Decomposition",
    subtitle = "idecomp=2, igb=5, 50–100 ns · Present in all 3 replicates",
    x = "Per-residue energy contribution (kcal/mol)", y = NULL
  ) +
  theme_pub(8.3) +
  theme(
    axis.text.y = element_text(size = 7.6, face = "bold", color = "#111111"),
    legend.position = "top",
    legend.margin = margin(-2, 0, -4, 0),
    legend.text = element_text(size = 6.9),
    legend.key.size = unit(8.5, "pt")
  ) +
  guides(fill = guide_legend(nrow = 1), shape = guide_legend(nrow = 1))

# Assemble Fig 6 (3 crisp rows × 2 cols)
fig6 <- ((pA | pB) / (pC | pD) / (pE | pF)) +
  plot_layout(heights = c(0.96, 1.02, 1.04)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 13.5, face = "bold", color = "#111111", family = "sans"))

ggsave(file.path(OUT, "Fig6_Controls_PTGS2_MMPBSA.png"), fig6, width = 13.6, height = 12.0, dpi = 600, bg = "white")
ggsave(file.path(OUT, "Fig6_Controls_PTGS2_MMPBSA.pdf"), fig6, width = 13.6, height = 12.0, device = cairo_pdf, bg = "white")
cat("[OK] Saved FULL Fig6_Controls_PTGS2_MMPBSA.png/.pdf (Eto+HBond+PTGS2+RMSF+MMPBSA+Decomp)\n")
