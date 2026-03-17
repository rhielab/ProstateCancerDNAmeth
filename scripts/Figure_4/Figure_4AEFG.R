## Figure_4AEFG.R
source("../figure_setup.R")

## FIGURE 4A
## Requires: DMR_matrix_5k

DMR_matrix_5k_final <- plot_normals_vs_tumors(
	x = DMR_matrix_5k,
	clinical_metrics = clinical_metrics,
	drop_repeat_id_block = TRUE,
	id_col = "ARRAY_SAMPLES",
	rename_columns = FALSE,
	out_prefix= "Fig4A_hypo5k_DMR",
	width = 15,
	height = 6
)

## SUPPLEMENTARY FIGURE 4
## Requires: DMR_matrix_5k (see figure_setup.R)

DMR_mat_num <- apply(
	as.matrix(DMR_matrix_5k[, !grepl("Red|DMR", colnames(DMR_matrix_5k))]),
	2, as.numeric
)
vals <- as.vector(DMR_mat_num)
vals <- vals[!is.na(vals) & vals >= 0 & vals <= 1]

ggplot(data.frame(beta = vals), aes(x = beta)) +
	geom_density() +
	theme_minimal() +
	labs(title = "Beta-value density (hypomethylated DMR matrix)",
		x = "Beta value",
		y = "Density")

ggsave("SuppFig4_betadensity.pdf", width = 5, height = 4)

## FIGURE 4E
## Requires: DMR_matrix_5k_final (Figure 4A above)

plot_cluster_stacked_bars(
	heatmap_result = DMR_matrix_5k_final,
	clinical_metrics = clinical_metrics,
	vars = c("ERG_IHC", "RP_GS_for_marked_extracted_region", "Race"),
	out_prefix = "Fig4E_hypo5k_DMR_enrichment",
	width = 6
)

plot_cluster_enrichment_tiles(
	heatmap_result = DMR_matrix_5k_final,
	clinical_metrics = clinical_metrics,
	id_col = "ARRAY_SAMPLES",
	vars = c("ERG", "Race", "RP_GG", "RP_GS_for_marked_extracted_region", "method"),
	out_prefix = "Fig4E_hypo5k_DMR_tiles",
	cluster_membership = DMR_matrix_5k_final$tumor_cluster_membership
)

## cluster-specific hypo DMRs → BED files
DMR_bed <- DMR_matrix_5k[, c("DMR", "chr", "start", "end")]	# adjust cols if needed

cluster_specific_cpgs_hypo_DMR <- find_cluster_specific_hypo(
	beta_mat = DMR_matrix_5k,
	cluster_df = DMR_matrix_5k_final$tumor_cluster_membership,
	hypo_cutoff = 0.5,
	min_frac_in = 1/3,
	max_frac_out = 1
)
write_cluster_beds(cluster_specific_cpgs_hypo_DMR, DMR_bed, "Fig4_hypo_cluster_DMRs", id_col = "DMR")

## FIGURE 4G
## Requires: DMR_matrix_5k_final (Figure 4A above)

cluster_cols <- c(
	"1" = "#66C1A6",
	"2" = "#aa97c7",
	"3" = "#EFCC6B",
	"4" = "#B3B3B3"
)


hypo_DMR_out <- summarize_clusters(DMR_matrix_5k, DMR_matrix_5k_final$tumor_cluster_membership)
message("Hypo DMR cluster summary:"); print(hypo_DMR_out$cluster_summary)

p_frac <- plot_frac_by_cluster(hypo_DMR_out$cluster_summary, cols = cluster_cols, ylimit = 100)
p_mean <- plot_mean_methylation(hypo_DMR_out$cluster_summary, cols = cluster_cols)

ggsave("Fig4G_hypo_frac_by_cluster.pdf", plot = p_frac, width = 6, height = 5)
ggsave("Fig4G_hypo_mean_methylation.pdf", plot = p_mean, width = 6, height = 5)

