## figure_5F.R
## Figure 5F: PMD_383 and PMD_384 methylation vs. Region Gleason Pattern

source("../pmd_data_utils.R")
source("../run_pmd_ordinal.R")
source("../plot_pmd_ordinal.R")

clinical_metrics <- read.delim(
	"../clinicopathological.variables.tsv",
			       fill = TRUE
)
clinical_metrics$ERG <- normalize_erg(clinical_metrics$ERG_IHC)
clinical_metrics$ERG <- factor(clinical_metrics$ERG, levels = c("Negative", "Focal Positive", "Positive"))

filelist_wgbs <- readLines("FFPE.WGBS.samples.txt")
tumor_matrix <- get_matrix(filelist_wgbs)
tumor_numeric <- get_matrix_numeric_keepna(tumor_matrix)
rownames(tumor_numeric) <- tumor_matrix$PMD

all_cols <- colnames(tumor_numeric)
clin_ids <- clinical_metrics[["ARRAY_SAMPLES"]]

# samples not in clinical (auto-tagged Normal)
ids_no_clin <- setdiff(all_cols, clin_ids)
cat("Not in clinical:\n"); print(ids_no_clin)

# samples whose ID matches normal_id_regex
regex_hits <- all_cols[grepl("(?i)red", all_cols, perl = TRUE)]
cat("Matches '(?i)red':\n"); print(regex_hits)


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

# Figure 5F - PMD_383
PMD_383_result <- plot_pmd_ordinal(
	pmd = "PMD_383",
	matrix_obj = tumor_numeric,
	clinical_df = clinical_metrics,
	outcome_col = "RP_GS_for_marked_extracted_region",
	id_col = "ARRAY_SAMPLES",
	gp_levels = c("Normal","3+3", "3+4", "4+3", "4+4", "4+5", "5+4", "5+5"),
	collapse_gs = "custom",
	collapse_map = collapse_45plus,
	gleason_pal = gs_pal,
	sig_show_only_significant = TRUE,
	sig_use_adjusted = FALSE,
	sig_alpha = 0.01,
	width = 5,
	verbose= TRUE,
	height = 4
)

p_383 <- PMD_383_result$dist_plot +
	theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
	coord_cartesian(ylim = c(0, 1.05), clip = "off") +
	scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1.0))

ggsave("fig5F_PMD_383_RP_GS_dist.pdf", p_383, width = 5, height = 4)
ggsave("fig5F_PMD_383_RP_GS_dist.png", p_383, width = 5, height = 4, dpi = 300)

# Figure 5F - PMD_384
PMD_384_result <- plot_pmd_ordinal(
	pmd = "PMD_384",
	matrix_obj = tumor_numeric,
	clinical_df = clinical_metrics,
	outcome_col = "RP_GS_for_marked_extracted_region",
	id_col = "ARRAY_SAMPLES",
	gp_levels = c("Normal","3+3", "3+4", "4+3", "4+4", "4+5", "5+4", "5+5"),
	collapse_gs = "custom",
	collapse_map = collapse_45plus,
	gleason_pal = gs_pal,
	sig_show_only_significant = TRUE,
	sig_use_adjusted = FALSE,
	sig_alpha = 0.01,
	width = 4,
	height = 4
)

p_384 <- PMD_384_result$dist_plot +
	theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
	coord_cartesian(ylim = c(0, 1.05), clip = "off") +
	scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1.0))

ggsave("fig5F_PMD_384_RP_GS_dist.pdf", p_384, width = 4, height = 4)
ggsave("fig5F_PMD_384_RP_GS_dist.png", p_384, width = 4, height = 4, dpi = 300)
