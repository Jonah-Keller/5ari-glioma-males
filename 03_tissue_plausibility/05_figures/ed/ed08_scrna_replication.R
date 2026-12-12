# Extended Data Fig. 8: single-cell and single-nucleus replication dot plots
# across Walchli (a), GBmap (b), Lin et al. (c), and Wu/Kim/Oh snRNA-seq
# cohorts (d). Output: 03_tissue_plausibility/outputs/ed08/ED08_scrna_replication.{pdf,png,svg}
suppressPackageStartupMessages({
  library(here); library(dplyr); library(readr); library(ggplot2); library(patchwork)
})
source(here::here("03_tissue_plausibility", "helpers", "fig2_style.R"))

AGG     <- here::here("03_tissue_plausibility", "data_aggregates")
OUT_DIR <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "outputs", "ed08"))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

theme_ed8 <- function() {
  theme_classic(base_size = 7.2, base_family = "Arial") +
    theme(
      text              = element_text(family = "Arial", colour = "black"),
      plot.title        = element_text(face = "bold", size = 7.8, hjust = 0, margin = margin(b = 2.5)),
      axis.title        = element_text(size = 7.0, colour = "black"),
      axis.text         = element_text(size = 6.6, colour = "black"),
      axis.line         = element_line(linewidth = 0.40, colour = "black"),
      axis.ticks        = element_line(linewidth = 0.40, colour = "black"),
      axis.ticks.length = unit(2.5, "pt"),
      strip.text        = element_text(face = "bold", size = 7.0, colour = "black"),
      strip.background  = element_blank(),
      panel.grid        = element_blank(),
      legend.title      = element_text(size = 6.2, face = "bold", colour = "black"),
      legend.text       = element_text(size = 6.2, colour = "black"),
      legend.background = element_blank(),
      legend.key        = element_blank(),
      legend.box        = "vertical",
      legend.spacing.y  = unit(1.5, "mm"),
      plot.margin       = margin(2.5, 4, 2.5, 4)
    )
}

# Panel a: Walchli atlas (sex-stratified, GBM vs temporal-lobe control).
wal <- read_csv(file.path(AGG, "walchli", "walchli_unsorted_by_sex.csv"), show_col_types = FALSE)
PANEL_CELLTYPES <- c("Tumor cells", "Stem cells", "Pericytes",
                     "Endothelial cells", "Smooth muscle cells",
                     "Microglia and Macrophages", "Astrocytes",
                     "Oligodendrocytes", "Neurons")
df_a <- wal %>%
  filter(gene %in% c("SRD5A1", "AR"),
         cell_type %in% PANEL_CELLTYPES,
         !is.na(sex)) %>%
  mutate(cell_type = factor(cell_type, levels = rev(PANEL_CELLTYPES)),
         gene      = factor(gene, levels = c("SRD5A1", "AR")),
         dataset   = factor(dataset, levels = c("GBM", "TL")),
         sex       = factor(sex, levels = c("Female", "Male")),
         pct_plot  = pmax(pct_expr, 0.005))

pa <- ggplot(df_a, aes(x = sex, y = cell_type, size = pct_plot, fill = mean_expr)) +
  geom_point(shape = 21, colour = "#222222", stroke = 0.35) +
  scale_size_continuous(name   = "% expressing",
                        limits = c(0, 0.40),
                        breaks = c(0.01, 0.05, 0.10, 0.25),
                        labels = c("1%", "5%", "10%", "25%"),
                        range  = c(1.5, 5.8)) +
  scale_fill_gradientn(name = "Mean expr.", colors = ramp_magenta(64)) +
  guides(
    fill = guide_colourbar(order = 1, barwidth = unit(3.0, "mm"), barheight = unit(14, "mm"),
                           frame.colour = "#222222", frame.linewidth = 0.25,
                           ticks.colour = "#222222"),
    size = guide_legend(order = 2, override.aes = list(shape = 21, fill = "grey75",
                                                       colour = "#222222", stroke = 0.35))
  ) +
  facet_grid(dataset ~ gene, switch = "y", scales = "free_x") +
  labs(title = "W\u00e4lchli atlas", x = NULL, y = NULL) +
  theme_ed8() +
  theme(strip.placement   = "outside",
        strip.text.x      = element_text(face = "bold.italic", size = 7.2),
        panel.spacing     = unit(2.2, "mm"),
        legend.key.height = unit(3.5, "mm"))

# Shared dot-plot builder for Panels b (GBmap) and c (Lin atlas).
PANEL_GENES <- c("SRD5A1", "SRD5A2", "AR")

make_atlas_dotplot <- function(d, x_levels, title_txt) {
  stopifnot(all(is.finite(d$pct_expr)), all(d$pct_expr >= 0 & d$pct_expr <= 1))
  d <- d %>% mutate(
    cell_state    = factor(cell_state, levels = x_levels),
    gene          = factor(gene, levels = PANEL_GENES),
    pct_expr_plot = pmax(pct_expr, 0.01)
  )
  ggplot(d, aes(x = cell_state, y = gene, size = pct_expr_plot, fill = mean_expr)) +
    geom_point(shape = 21, colour = "#222222", stroke = 0.35) +
    scale_size_continuous(name   = "% expressing",
                          limits = c(0, 1),
                          breaks = c(0.01, 0.05, 0.10, 0.25, 0.50),
                          labels = c("1%", "5%", "10%", "25%", "50%"),
                          range  = c(1.9, 7.0)) +
    scale_fill_gradientn(name = "Mean expr.", colors = ramp_magenta(64)) +
    scale_y_discrete(limits = rev, expand = expansion(add = 0.55)) +
    scale_x_discrete(expand = expansion(add = 0.55)) +
    guides(
      fill = guide_colourbar(order = 1, barwidth = unit(3.0, "mm"), barheight = unit(12, "mm"),
                             frame.colour = "#222222", frame.linewidth = 0.25,
                             ticks.colour = "#222222"),
      size = guide_legend(order = 2, override.aes = list(shape = 21, fill = "grey75",
                                                         colour = "#222222", stroke = 0.35))
    ) +
    labs(title = title_txt, x = NULL, y = NULL) +
    theme_ed8() +
    theme(axis.text.x       = element_text(angle = 32, hjust = 1, vjust = 1, size = 6.6),
          axis.text.y       = element_text(face = "italic", size = 7.0),
          legend.key.height = unit(3.4, "mm"))
}

# Panel b: GBmap (7 states including Oligodendrocyte).
g_all <- read_csv(file.path(AGG, "scrna_atlases", "gbmap_by_state.csv"),
                  show_col_types = FALSE)
g_levels <- c("AC-like", "OPC-like", "NPC-like", "MES-like",
              "TAM-BDM", "TAM-MG", "Oligodendrocyte")
g_df  <- g_all %>%
  filter(gene %in% PANEL_GENES,
         stratum %in% g_levels) %>%
  transmute(cell_state = stratum, gene, n_cells, pct_expr = pct_expr / 100, mean_expr)
pb <- make_atlas_dotplot(g_df, g_levels, "GBmap")

# Panel c: Lin atlas (10 cell types including Oligodendrocyte).
l_all <- read_csv(file.path(AGG, "scrna_atlases", "lin_by_celltype.csv"),
                  show_col_types = FALSE) %>%
  filter(gene %in% PANEL_GENES) %>%
  transmute(cell_state = cell_type, gene, n_cells,
            pct_expr = pct_expr / 100, mean_expr)
l_levels <- intersect(c("AC-like", "OPC-like", "NPC-like", "MES-like",
                        "TAM1", "TAM2", "TAM3", "TAM4", "Monocytes",
                        "Oligodendrocyte"),
                      unique(l_all$cell_state))
l_df   <- l_all %>% filter(cell_state %in% l_levels)
pc <- make_atlas_dotplot(l_df, l_levels, "Lin atlas")

# Panel d: additional snRNA-seq cohorts (Wu 2025, Kim 2025, Oh 2026).
wu <- read_csv(file.path(AGG, "wu2025", "rna_pseudobulk_donor.csv"), show_col_types = FALSE) %>%
  filter(gene %in% PANEL_GENES) %>%
  group_by(compartment, gene) %>%
  summarise(n = sum(n_nuclei),
            pct_expr = sum(n_nuclei * pct_detected / 100) / sum(n_nuclei),
            cp10k    = sum(n_nuclei * cp10k) / sum(n_nuclei),
            .groups  = "drop") %>%
  filter(compartment %in% c("Malignant", "Astrocyte", "OPC", "Oligodendrocyte", "Myeloid", "Neuron")) %>%
  transmute(cohort = "Wu 2025 (GBM)",
            cell_state = recode(compartment, Oligodendrocyte = "Oligo"),
            gene, pct_expr, cp10k)

kim <- read_csv(file.path(AGG, "kim2025", "celltype_detection.csv"), show_col_types = FALSE) %>%
  filter(gene %in% PANEL_GENES) %>%
  group_by(celltype, gene) %>%
  summarise(n = sum(n_nuclei),
            pct_expr = sum(n_detected) / sum(n_nuclei),
            cp10k    = sum(n_nuclei * cp10k) / sum(n_nuclei),
            .groups  = "drop") %>%
  filter(celltype %in% c("Astro_NSC", "OPC", "Mural", "Oligo", "Microglia", "ExcNeuron")) %>%
  transmute(cohort = "Kim 2025 (GBM)",
            cell_state = recode(celltype, Astro_NSC = "Astro/NSC", ExcNeuron = "Neuron"),
            gene, pct_expr, cp10k)

oh <- read_csv(file.path(AGG, "oh2026_snrna", "gene_detection.csv"), show_col_types = FALSE) %>%
  filter(gene %in% PANEL_GENES,
         group %in% c("Cortex_control", "SVZ_tumor_free", "SVZ_infiltrated", "Tumor")) %>%
  group_by(group, gene) %>%
  summarise(n = sum(n_nuclei),
            pct_expr = sum(n_detected) / sum(n_nuclei),
            cp10k    = sum(n_nuclei * cp10k) / sum(n_nuclei),
            .groups  = "drop") %>%
  transmute(cohort = "Oh 2026 (SVZ\u2013GBM)",
            cell_state = recode(group,
                                Cortex_control  = "Cortex",
                                SVZ_tumor_free  = "SVZ free",
                                SVZ_infiltrated = "SVZ infil.",
                                Tumor           = "Tumor"),
            gene, pct_expr, cp10k)

df_d <- bind_rows(wu, kim, oh) %>%
  mutate(
    cohort = factor(cohort, levels = c("Wu 2025 (GBM)", "Kim 2025 (GBM)", "Oh 2026 (SVZ\u2013GBM)")),
    gene   = factor(gene, levels = PANEL_GENES),
    cell_state = factor(cell_state, levels = c(
      "Malignant", "Astrocyte", "Astro/NSC", "OPC", "Mural", "Myeloid", "Microglia", "Oligo", "Neuron",
      "Cortex", "SVZ free", "SVZ infil.", "Tumor"
    )),
    pct_plot = pmax(pct_expr, 0.005)
  )

pd <- ggplot(df_d, aes(x = cell_state, y = gene, size = pct_plot, fill = cp10k)) +
  geom_point(shape = 21, colour = "#222222", stroke = 0.35) +
  scale_size_continuous(name   = "% expressing",
                        limits = c(0, 0.35),
                        breaks = c(0.01, 0.05, 0.10, 0.25),
                        labels = c("1%", "5%", "10%", "25%"),
                        range  = c(1.7, 6.2)) +
  scale_fill_gradientn(name = "Mean CP10k", colors = ramp_magenta(64)) +
  scale_y_discrete(limits = rev, expand = expansion(add = 0.55)) +
  scale_x_discrete(expand = expansion(add = 0.60)) +
  guides(
    fill = guide_colourbar(order = 1, barwidth = unit(3.0, "mm"), barheight = unit(12, "mm"),
                           frame.colour = "#222222", frame.linewidth = 0.25,
                           ticks.colour = "#222222"),
    size = guide_legend(order = 2, override.aes = list(shape = 21, fill = "grey75",
                                                       colour = "#222222", stroke = 0.35))
  ) +
  facet_grid(. ~ cohort, scales = "free_x", space = "free_x") +
  labs(title = "Additional snRNA-seq cohorts", x = NULL, y = NULL) +
  theme_ed8() +
  theme(strip.background  = element_rect(fill = "grey95", colour = NA),
        strip.text        = element_text(face = "bold", size = 6.8, margin = margin(t = 2, b = 2)),
        panel.spacing     = unit(3.0, "mm"),
        axis.text.x       = element_text(angle = 32, hjust = 1, vjust = 1, size = 6.4),
        axis.text.y       = element_text(face = "italic", size = 7.0),
        legend.key.height = unit(3.4, "mm"))

# Assemble four-row composite at 183 mm width.
tag_theme <- theme(plot.tag = element_text(face = "bold", size = 9.0, family = "Arial"),
                   plot.tag.position = c(0.0, 0.99))
fig <- (patchwork::free(pa + labs(tag = "a") + tag_theme, side = "l") /
        (pb + labs(tag = "b") + tag_theme) /
        (pc + labs(tag = "c") + tag_theme) /
        (pd + labs(tag = "d") + tag_theme)) +
  plot_layout(heights = c(1.45, 0.85, 0.85, 0.92))

fig2_save(fig, "ED08_scrna_replication", OUT_DIR, width_mm = NM_DC_W_MM, height_mm = 238)
cat(sprintf("[done] ed08_scrna_replication.R -> %s\n", OUT_DIR))
