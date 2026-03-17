## Supplemental_Figure4A.R
source("../figure_setup.R")

## SUPPLEMENTARY FIGURE 4A
## These must run before Figure 3A, because their outputs set the row and column order with the
## dichtomized data

hypo_5k_cat_output <- plot_normals_vs_tumors(
	x = hypo_5k_cat,
	clinical_metrics = clinical_metrics,
	cluster_rows = TRUE,
	cluster_normals = TRUE,
	k_col = 6,
	out_prefix = "SuppFig3A_hypo5k_CAT",
	linkage = "ward.D2",
	heatmap_colors = "grey",
	rename_columns = TRUE
)

