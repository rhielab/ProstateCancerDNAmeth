## Figure_3AEFG.R
source("../figure_setup.R")

## SUPPLEMENTARY FIGURE 3A
## These must run before Figure 3A, because their outputs set the row and column order with the
## dichtomized data

hyper_5k_cat_output <- plot_normals_vs_tumors(
	x = hyper_5k_cat,
	clinical_metrics = clinical_metrics,
	cluster_rows = TRUE,
	cluster_normals = TRUE,
	k_col = 6,
	out_prefix = "SuppFig3A_hyper5k_CAT",
	height = 5,
	width = 15,
	linkage = "ward.D2",
	heatmap_colors = "grey",
	rename_columns = FALSE
)


## FIGURE 3A
## Requires: hyper_5k_cat_output, which is above

hyper_5k_final <- plot_normals_vs_tumors(
	x = hyper_5k,
	clinical_metrics = clinical_metrics,
	drop_repeat_id_block = TRUE,
	id_col = "ARRAY_SAMPLES",
	row_order = hyper_5k_cat_output$order$rows,
	tumor_order = hyper_5k_cat_output$order$tumors,
	normal_order = hyper_5k_cat_output$order$normals,
	tumor_cluster = hyper_5k_cat_output$tumor_cluster_membership,
	use_precomputed_col_clusters = TRUE,
	rename_columns = FALSE,
	out_prefix = "Fig3A_hyper5k",
	width = 15,
	height = 6
)

cluster_specific_cpgs <- find_cluster_specific_hyper(
	beta_mat = hyper_5k,
	cluster_df = hyper_5k_final$tumor_cluster_membership,
	hyper_cutoff = 0.3,
	min_frac_in = 1/3,
	max_frac_out = 1
)
message("hyper CpGs per cluster:"); print(table(cluster_specific_cpgs$cluster))
## make the cluster bedfiles for the CpGs
write_cluster_beds(cluster_specific_cpgs, cpg_bed, "Fig3A_hyper_cluster_CpGs", id_col = "CpG")

## FIGURE 3E and FIGURE 3F
## Requires: hyper_5k_final (Figure 3A above)

plot_cluster_stacked_bars(
	heatmap_result = hyper_5k_final,
	clinical_metrics = clinical_metrics,
	vars = c("ERG_IHC", "RP_GS_for_marked_extracted_region", "Race"),
	out_prefix = "Fig3E_hyper5k_enrichment",
	width = 6
)


## FIGURE 3G

hyper_all <- read.delim("/Users/clairestevens/PMD_files_FFPE_Project/hypermethylated_all_array_comp.first10k.tsv")
names(hyper_all) <- gsub(".", "-", names(hyper_all), fixed = TRUE)

beta_mat <- apply(hyper_all, 2, as.numeric)
rownames(beta_mat) <- rownames(hyper_all)
beta_mat <- ifelse(beta_mat > 0.3, 1, 0)

cluster_df <- hyper_5k_cat_output$tumor_cluster_membership
clusters <- setNames(cluster_df$cluster, cluster_df$sample)
clusters <- clusters[colnames(beta_mat)]

cpg_keep <- rownames(beta_mat)[rowSums(beta_mat, na.rm = TRUE) > 0]
cluster_levels <- sort(unique(clusters))

frac_cpgs_hyper50 <- sapply(cluster_levels, function(k) {
        samp_idx <- which(clusters == k)
        sub <- beta_mat[cpg_keep, samp_idx, drop = FALSE]
        mean(rowMeans(sub, na.rm = TRUE) >= 0.5, na.rm = TRUE)
})
names(frac_cpgs_hyper50) <- as.character(cluster_levels)

df_plot <- data.frame(
        cluster = names(frac_cpgs_hyper50),
        frac = as.numeric(frac_cpgs_hyper50),
        n_samples = as.integer(table(clusters)[names(frac_cpgs_hyper50)])
)

cluster_cols <- c("1"="#66C1A6","2"="#CF938C","3"="#D58EC4","4"="#B6D84B","5"="#EFCC6B","6"="#B3B3B3")

Figure3G <- ggplot(df_plot, aes(x = factor(cluster), y = frac * 100, fill = factor(cluster))) +
        geom_col() +
        scale_fill_manual(values = cluster_cols) +
        scale_y_continuous(limits = c(0, 35), expand = c(0, 0)) +
        labs(
                x = "Tumor cluster",
                y = "% of CpGs hyper in \u22651/3 of cluster samples",
                title = "Fraction of hypermethylated CpGs by Cluster",
                fill = "Cluster"
        ) +
        theme_minimal(base_size = 14) +
        theme(
                axis.text = element_text(size = 14, face = "bold", color = "black"),
                axis.title = element_text(size = 14, face = "bold", color = "black"),
                plot.title = element_text(size = 14, face = "bold", color = "black", hjust = 0.5),
                plot.subtitle = element_text(size = 12, face = "bold", color = "black", hjust = 0.5),
                legend.text = element_text(size = 14, face = "bold", color = "black"),
                legend.title = element_text(size = 14, face = "bold", color = "black"),
                panel.background = element_rect(fill = "white"),
                panel.grid.major.y = element_line(color = "grey"),
                panel.grid.major.x = element_blank(),
                axis.ticks = element_line(color = "black"),
                axis.ticks.length = unit(0.3, "cm"),
                axis.ticks.y = element_blank(),
                panel.border = element_rect(linewidth = 1.5, color = "black", fill = NA)
        )
	

ggsave("Figure3G.pdf", plot = Figure3G, width = 6, height = 6)



