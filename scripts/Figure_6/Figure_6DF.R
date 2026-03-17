## figure_6EFG.R
## Figure 6E: PMD_4 - early PMD (Gleason)
## Figure 6F: PMD_977- late PMD (Gleason)
## Figure 6G: PMD_1961 - stepwise PMD (Gleason); PMD_256 (ERG)

source("../pmd_data_utils.R")
source("../run_pmd_ordinal.R")
source("../plot_pmd_ordinal.R")

clinical_metrics <- read.delim(
"../clinicopathological.variables.tsv",
        fill = TRUE
)
clinical_metrics$ERG <- normalize_erg(clinical_metrics$ERG_IHC)
clinical_metrics$ERG <- factor(clinical_metrics$ERG, levels = c("Negative", "Focal Positive", "Positive"))

filelist_wgbs <- readLines("../Figure_5/FFPE.WGBS.samples.txt")
tumor_matrix <- get_matrix(filelist_wgbs)
tumor_numeric <- get_matrix_numeric_keepna(tumor_matrix)
rownames(tumor_numeric) <- tumor_matrix$PMD
collapse_45plus <- c("4+5" = "4+5+", "5+4" = "4+5+", "5+5" = "4+5+")

gs_pal <- c(
	"Normal" = "royalblue",
	"3+3" = "#4DB6AC",
	"3+4" = "#81C784",
	"4+3" = "#FFD54F",
	"4+4" = "#FB8C00",
	"4+5" = "#E57373",
	"5+4" = "#D32F2F",
	"5+5" = "#6D4C41"
)

erg_pal <- c(
	"Normal" = "royalblue",
	"Negative" = "#4DB6AC",
	"Focal Positive" = "#FFD54F",
	"Positive" = "#E57373"
)

# Figure 6E - PMD_4 (early PMD)
PMD_4_result <- plot_pmd_ordinal(
  pmd = "PMD_4",
  matrix_obj = tumor_numeric,
  clinical_df = clinical_metrics,
  sig_show_only_significant = TRUE,
  sig_use_adjusted = FALSE,
  sig_alpha = 0.05,
  outcome_col = "RP_GS_for_marked_extracted_region",
  id_col = "ARRAY_SAMPLES",
  collapse_gs = "custom",
  collapse_map = collapse_45plus,
  gleason_pal = c(
    "Normal" = "royalblue", "3+3"="#4DB6AC","3+4"="#81C784","4+3"="#FFD54F",
    "4+4"="#FB8C00","4+5"="#E57373","5+4"="#D32F2F","5+5"="#6D4C41"
  ),
  width = 5,
  height = 4
)

p_6E <- PMD_4_result$dist_plot +
	theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
	coord_cartesian(ylim = c(0, 1.05), clip = "off") +
	scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1.0))

ggsave("fig6E_PMD_4_RP_GS_dist.pdf", p_6E, width = 6, height = 4)
ggsave("fig6E_PMD_4_RP_GS_dist.png", p_6E, width = 6, height = 4, dpi = 300)

# Figure 6F - PMD_977 (late PMD)
PMD_977_result <- plot_pmd_ordinal(
	pmd = "PMD_977",
	matrix_obj = tumor_numeric,
	clinical_df = clinical_metrics,
	outcome_col = "RP_GS_for_marked_extracted_region",
	id_col = "ARRAY_SAMPLES",
	gp_levels = c("3+3", "3+4", "4+3", "4+4", "4+5", "5+4", "5+5"),
	collapse_gs = "custom",
	collapse_map = collapse_45plus,
	gleason_pal = gs_pal,
	sig_show_only_significant = TRUE,
	sig_use_adjusted = FALSE,
	sig_alpha = 0.05,
	width = 5,
	height = 4
)

p_6F <- PMD_977_result$dist_plot +
	theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
	coord_cartesian(ylim = c(0, 1.05), clip = "off") +
	scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1.0))

ggsave("fig6F_PMD_977_late_dist.pdf", p_6F, width = 5, height = 4)
ggsave("fig6F_PMD_977_late_dist.png", p_6F, width = 5, height = 4, dpi = 300)

# Figure 6G - PMD_1961 (stepwise, Gleason)
PMD_1961_result <- plot_pmd_ordinal(
	pmd = "PMD_1961",
	matrix_obj = tumor_numeric,
	clinical_df = clinical_metrics,
	outcome_col = "RP_GS_for_marked_extracted_region",
	id_col = "ARRAY_SAMPLES",
	gp_levels = c("3+3", "3+4", "4+3", "4+4", "4+5", "5+4", "5+5"),
	collapse_gs = "custom",
	collapse_map = collapse_45plus,
	gleason_pal = gs_pal,
	sig_show_only_significant = TRUE,
	sig_use_adjusted = FALSE,
	sig_alpha = 0.05,
	width = 5,
	height = 4
)

p_6G_gs <- PMD_1961_result$dist_plot +
	theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
	coord_cartesian(ylim = c(0, 1.2), clip = "off") +
	scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1.0))

ggsave("fig6G_PMD_1961_stepwise_dist.pdf", p_6G_gs, width = 5, height = 4)
ggsave("fig6G_PMD_1961_stepwise_dist.png", p_6G_gs, width = 5, height = 4, dpi = 300)

# Figure 6G - PMD_256 (ERG)
PMD_256_result <- plot_pmd_ordinal(
	pmd = "PMD_256",
	matrix_obj = tumor_numeric,
	clinical_df = clinical_metrics,
	id_col = "ARRAY_SAMPLES",
	outcome_col = "ERG",
	gp_levels = c("Positive", "Focal Positive", "Negative"),
	gleason_pal = erg_pal,
	sig_mode = "all",
	width = 4,
	height = 4
)

p_6G_erg <- PMD_256_result$dist_plot +
	theme(axis.text.x = element_text(angle = 25, hjust = 1)) +
	coord_cartesian(ylim = c(0, 1.2), clip = "off") +
	scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1.0))

ggsave("fig6F_PMD_256_ERG_dist.pdf", p_6G_erg, width = 5, height = 4)
ggsave("fig6F_PMD_256_ERG_dist.png", p_6G_erg, width = 4, height = 4, dpi = 300)
