## Supplemental_Figure5.R
source("../figure_setup.R")

## DMR_matrix_5k_final is needed for the Supp Fig 5C cluster overlay.

DMR_matrix_5k_final <- plot_normals_vs_tumors(
	x = DMR_matrix_5k,
	clinical_metrics = clinical_metrics,
	drop_repeat_id_block = TRUE,
	id_col = "ARRAY_SAMPLES",
	rename_columns = FALSE,
	out_prefix = "Fig4A_hypo5k_DMR",
	width = 15,
	height = 6
)

## SUPPLEMENTARY FIGURE 5B
## WGBS PMD heatmap

PMD.WGBS <- plot_normals_vs_tumors(
	x = all.tumor.numeric.matrix.all.WGBS,
	clinical_metrics = clinical_metrics,
	cluster_rows = TRUE,
	cluster_normals = TRUE,
	k_col = 4,
	out_prefix = "SuppFig5B_PMD_WGBS",
	metric = "euclidean",
	linkage = "ward.D2",
	width = 12,
	height = 6
)

## SUPPLEMENTARY FIGURE 5C
## Requires: DMR_matrix_5k_final (Fig 4A, above), PMD.WGBS (Supp Fig 5B above)

plot_normals_vs_tumors(
	x = all.tumor.numeric.matrix.all.WGBS,
	extra_cluster_df = DMR_matrix_5k_final$tumor_cluster_membership,
	clinical_metrics = clinical_metrics,
	extra_cluster_name = "Hypo5kCluster",
	cluster_rows = TRUE,
	cluster_normals = TRUE,
	k_col = 4,
	height = 20,
	out_prefix = "SuppFig5C_PMD_plusHypo5k",
	rename_columns = FALSE
)

plot_cluster_stacked_bars(
	heatmap_result = PMD.WGBS,
	clinical_metrics = clinical_metrics,
	id_col = "ARRAY_SAMPLES",
	vars = c("ERG_IHC", "Race", "RP_GG", "RP_GS_for_marked_extracted_region", "method"),
	out_prefix = "SuppFig5C_PMD_bars"
)

plot_cluster_enrichment_tiles(
	heatmap_result = PMD.WGBS,
	clinical_metrics = clinical_metrics,
	id_col = "ARRAY_SAMPLES",
	vars = c("ERG", "Race", "RP_GG", "RP_GS_for_marked_extracted_region", "method"),
	out_prefix = "SuppFig5C_PMD_tiles",
	cluster_membership = PMD.WGBS$tumor_cluster_membership
)

## SUPPLEMENTARY FIGURE 5D
## Solo-CpG PMD heatmap.

plot_normals_vs_tumors(
	x = all.tumor.numeric.matrix.solo,
	clinical_metrics = clinical_metrics,
	cluster_rows = TRUE,
	cluster_normals = TRUE,
	k_col = 4,
	out_prefix = "SuppFig5D_solo_CpG_PMD",
	linkage = "ward.D2",
	rename_columns = TRUE,
	width = 15
)

