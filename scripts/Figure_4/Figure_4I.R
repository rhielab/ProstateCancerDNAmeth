## Figure 4I: DMR_2745 methylation vs. Region Gleason Pattern
## Uses dmr_ordinal$aligned_matrix (sample-aligned from run_pmd_ordinal)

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

coord_cols <- c("DMR", "chr", "start", "end")
value_cols <- setdiff(names(DMR_matrix), coord_cols)
DMR_matrix[, (value_cols) := lapply(.SD, as.numeric), .SDcols = value_cols]
DMR_matrix <- na.omit(DMR_matrix)

dmr_coords <- as.data.frame(DMR_matrix[, c("chr", "start", "end", "DMR")])

DMR_numeric_matrix <- get_matrix_numeric_keepna(DMR_matrix)
rownames(DMR_numeric_matrix) <- DMR_matrix$DMR
DMR_numeric_matrix <- na.omit(DMR_numeric_matrix)

mapping_levels <- c("4+5" = "4+5+", "5+4" = "4+5+", "5+5" = "4+5+")

# run genome-wide ordinal regression to get aligned matrix
dmr_ordinal <- run_pmd_ordinal(
	mat = DMR_numeric_matrix,
	clinical_df = clinical_metrics,
	coords_df = dmr_coords,
	outcome_col = "RP_GS_for_marked_extracted_region",
	padjust_method = "bonferroni",
	feature_prefix = "DMR_",
	coords_id_col = "DMR"
)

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

# Figure 4I - DMR_2745
DMR_2745_result <- plot_pmd_ordinal(
	pmd = "DMR_2745",
	matrix_obj = dmr_ordinal$aligned_matrix,
	clinical_df = clinical_metrics,
	outcome_col = "RP_GS_for_marked_extracted_region",
	id_col = "ARRAY_SAMPLES",
	gp_levels = c("3+3", "3+4", "4+3", "4+4", "4+5", "5+4", "5+5"),
	collapse_gs = "custom",
	collapse_map = mapping_levels,
	gleason_pal = gs_pal,
	sig_show_only_significant = TRUE,
	sig_use_adjusted = FALSE,
	sig_alpha = 0.01,
	width = 4,
	height = 4
)

p_4I <- DMR_2745_result$dist_plot +
	theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
	coord_cartesian(ylim = c(0, 1.05), clip = "off") +
	scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1.0))

ggsave("fig4I_DMR_2745_RP_GS_dist.pdf", p_4I, width = 4, height = 4)
ggsave("fig4I_DMR_2745_RP_GS_dist.png", p_4I, width = 4, height = 4, dpi = 300)
