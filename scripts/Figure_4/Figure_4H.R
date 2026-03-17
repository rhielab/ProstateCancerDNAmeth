## figure_4H.R

source("../pmd_data_utils.R")
source("../run_pmd_ordinal.R")
source("../plot_pmd_ordinal.R")

clinical_metrics <- read.delim(
"../clinicopathological.variables.tsv",
	fill = TRUE
)
clinical_metrics$ERG <- normalize_erg(clinical_metrics$ERG_IHC)
clinical_metrics$ERG <- factor(clinical_metrics$ERG, levels = c("Negative", "Focal Positive", "Positive"))

filelist_dmr <- readLines("DMR.filelist.txt")
DMR_matrix <- get_matrix_DMR(filelist_dmr)
DMR_matrix_for_ordinal <- get_matrix_numeric_keepna(DMR_matrix)
rownames(DMR_matrix_for_ordinal) <- DMR_matrix$DMR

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

# Figure 4H - DMR_2746
DMR_2746_result <- plot_pmd_ordinal(
	pmd = "DMR_2746",
	matrix_obj = DMR_matrix_for_ordinal,
	clinical_df = clinical_metrics,
	outcome_col = "RP_GS_for_marked_extracted_region",
	id_col = "ARRAY_SAMPLES",
	gp_levels = c("3+3", "3+4", "4+3", "4+4", "4+5", "5+4", "5+5"),
	collapse_gs = "custom",
	collapse_map = collapse_45plus,
	gleason_pal = gs_pal,
	sig_show_only_significant = TRUE,
	sig_use_adjusted = FALSE,
	sig_alpha = 0.01,
	width = 4,
	height = 4
)

p_2746 <- DMR_2746_result$dist_plot +
	theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
	coord_cartesian(ylim = c(0, 1.05), clip = "off") +
	scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1.0))

ggsave("fig4H_DMR_2746_RP_GS_dist.pdf", p_2746, width = 4, height = 4)
ggsave("fig4H_DMR_2746_RP_GS_dist.png", p_2746, width = 4, height = 4, dpi = 300)

# Figure 4H - DMR_2745
DMR_2745_result <- plot_pmd_ordinal(
	pmd = "DMR_2745",
	matrix_obj = DMR_matrix_for_ordinal,
	clinical_df = clinical_metrics,
	outcome_col = "RP_GS_for_marked_extracted_region",
	id_col = "ARRAY_SAMPLES",
	gp_levels = c("3+3", "3+4", "4+3", "4+4", "4+5", "5+4", "5+5"),
	collapse_gs = "custom",
	collapse_map = collapse_45plus,
	gleason_pal = gs_pal,
	sig_show_only_significant = TRUE,
	sig_use_adjusted = FALSE,
	sig_alpha = 0.01,
	width = 4,
	height = 4
)

p_2745 <- DMR_2745_result$dist_plot +
	theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
	coord_cartesian(ylim = c(0, 1.05), clip = "off") +
	scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1.0))

ggsave("fig4H_DMR_2745_RP_GS_dist.pdf", p_2745, width = 4, height = 4)
ggsave("fig4H_DMR_2745_RP_GS_dist.png", p_2745, width = 4, height = 4, dpi = 300)
