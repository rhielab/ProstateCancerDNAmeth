## figure_setup.R
library(ggplot2)
library(dplyr)
library(pheatmap)
library(stringr)
library(fastcluster)
library(RColorBrewer)
library(data.table)
library(readr)
library(tibble)
library(grid)
library(ConsensusClusterPlus)

source("/project2/rhie_130/suhn/claireas/FFPE_Project/scripts/plot_normals_vs_tumors.R")


read_bedgraph_DMR <- function(file_path) {
    bed1 <- fread(file = file_path, sep = "\t", header = FALSE, drop = c(4:9))
    colnames(bed1) <- c("chr", "start", "end", "fraction")
    colnames(bed1)[4] <- paste(colnames(bed1)[4], basename(file_path), sep = "_")
    bed1
}

get_matrix_DMR <- function(x) {
    bedgraphs <- Filter(Negate(is.null), lapply(x, read_bedgraph_DMR))
    merged.tumor <- Reduce(function(x, y) merge(x, y, by = c("chr", "start", "end"), all = TRUE), bedgraphs)
    colnames(merged.tumor) <- sub(".avgmeth.*.DMRs*.bed*", "", colnames(merged.tumor))
    colnames(merged.tumor) <- sub("fraction_*", "", colnames(merged.tumor))
    DMR <- paste("DMR", 1:nrow(merged.tumor), sep = "_")
    cbind(DMR, merged.tumor)
}

read_bedgraph <- function(file_path) {
	bed1 <- fread(file = file_path, sep = "\t", header = FALSE)
	colnames(bed1) <- c("chr", "start", "end", "fraction")
	colnames(bed1)[4] <- paste("fraction", basename(file_path), sep = "_")
	bed1
}

get_matrix <- function(x) {
	bedgraphs <- Filter(Negate(is.null), lapply(x, read_bedgraph))
	m <- Reduce(function(a, b) merge(a, b, by = c("chr", "start", "end"), all = TRUE), bedgraphs)
	colnames(m) <- sub(".avgmeth.*.PMDs.bed*", "", colnames(m))
	colnames(m) <- sub("fraction_*", "", colnames(m))
	cbind(PMD = paste0("PMD_", seq_len(nrow(m))), m)
}


get_matrix_numeric <- function(x) {
	na.omit(as.matrix(sapply(x[, -c(1:4)], as.numeric)))
}

get_matrix_numeric_keepna <- function(x) {
	as.matrix(sapply(x[, -c(1:4)], as.numeric))
}

prep_keep_wgbs_when_paired <- function(
	x,
	clinical_metrics,
	id_col = "ARRAY_SAMPLES",
	normal_regex = "(?i)\\bred\\b",
	prefer_wgbs_when_paired	= TRUE,
	drop_only_if_same_aliquot = TRUE,
	aliquot_tags = c("TBL", "TGR", "TGB", "TBK", "RED", "BLK", "WGBS", "ARRAY"),
	verbose = TRUE
) {
	if (!is.matrix(x)) x <- as.matrix(x)
	if (is.null(colnames(x))) stop("x must have colnames (sample IDs).")

	is_normal_name <- function(nm, rx = normal_regex) {
		if (is.null(rx) || identical(rx, ""))
			grepl("(?i)(?:^|[^A-Za-z0-9])red(?:[^A-Za-z0-9]|$)", nm, perl = TRUE)
		else
			grepl(rx, nm, perl = TRUE)
	}
	is_normal <- vapply(colnames(x), is_normal_name, logical(1))
	cols_norm <- colnames(x)[is_normal]
	cols_tum	<- colnames(x)[!is_normal]

	keep_tum <- intersect(cols_tum, clinical_metrics[[id_col]])

	clin <- clinical_metrics[match(keep_tum, clinical_metrics[[id_col]]), , drop = FALSE]
	rownames(clin) <- clin[[id_col]]
	clin$.sample	 <- rownames(clin)

	infer_method <- function(id) {
		u <- toupper(as.character(id))
		if (grepl("(WGBS|TGB|TGR|TBK|RED)", u)) return("WGBS")
		if (grepl("(TBL|ARRAY)", u))						return("Array")
		NA_character_
	}
	if (!"method" %in% names(clin)) {
		clin$method <- vapply(clin$.sample, infer_method, character(1))
	} else {
		miss <- is.na(clin$method) | clin$method == ""
		clin$method[miss] <- vapply(clin$.sample[miss], infer_method, character(1))
	}
	clin$method <- factor(clin$method, levels = c("Array", "WGBS"))

	normalize_pair <- function(id) {
		s <- toupper(trimws(as.character(id)))
		s <- str_replace(s,		 "[-_]\\d{8}(?:[._-].*)?$", "")
		s <- str_replace_all(s, "(?:^|[_-])(ARRAY|WGBS|TBL|TGB|TGR|TBK|RED|BLK)(?:$|[_-])", "_")
		s <- str_replace_all(s, "[^A-Z0-9]+", "_")
		s <- str_replace_all(s, "_+", "_")
		s <- str_replace_all(s, "^_|_$", "")
		out <- str_extract(s, "ID\\d+_[A-Z]\\d+")
		if (is.na(out)) out <- str_extract(s, "ID\\d+")
		out
	}
	clin$PairID <- vapply(clin$.sample, normalize_pair, character(1))

	tag_rx <- paste0("(", paste(aliquot_tags, collapse = "|"), ")")
	clin$Aliquot <- str_extract(toupper(as.character(clin$.sample)), tag_rx)

	pair_levels <- unique(clin$PairID)
	has_both <- setNames(logical(length(pair_levels)), pair_levels)
	for (pid in pair_levels) {
		mset <- unique(na.omit(as.character(clin$method[clin$PairID == pid])))
		has_both[pid] <- length(mset) >= 2
	}
	clin$PairedFlag <- factor(ifelse(has_both[clin$PairID], "WGBS+Array", "Single"),
														levels = c("WGBS+Array", "Single"))

	clin$drop <- FALSE
	if (prefer_wgbs_when_paired) {
		for (pid in pair_levels) {
			idx <- which(clin$PairID == pid)
			if (!has_both[pid] || !length(idx)) next
			idx_w <- idx[clin$method[idx] == "WGBS"]
			idx_a <- idx[clin$method[idx] == "Array"]
			if (!length(idx_a) || !length(idx_w)) next
			if (!drop_only_if_same_aliquot) {
				clin$drop[idx_a] <- TRUE
			} else {
				wgbs_tags <- unique(na.omit(clin$Aliquot[idx_w]))
				for (ia in idx_a)
					if (!is.na(clin$Aliquot[ia]) && clin$Aliquot[ia] %in% wgbs_tags)
						clin$drop[ia] <- TRUE
			}
		}
	}

	dropped <- clin[clin$drop,	c(".sample", "PairID", "method", "Aliquot", "PairedFlag"), drop = FALSE]
	kept		<- clin[!clin$drop, c(".sample", "PairID", "method", "Aliquot", "PairedFlag"), drop = FALSE]

	keep_tum_final <- kept$.sample[kept$.sample %in% colnames(x)]
	cols_norm2		 <- cols_norm[cols_norm %in% colnames(x)]
	x_filt				 <- x[, c(cols_norm2, keep_tum_final), drop = FALSE]

	if (verbose) {
		message("Normals in x:		", length(cols_norm2))
		message("Tumors aligned:	", length(keep_tum))
		message("Tumors kept:		 ", length(keep_tum_final))
		message("Tumors dropped:	", nrow(dropped))
		print(table(kept$method, useNA = "ifany"))
	}
	list(x = x_filt, clinical_kept = kept, clinical_dropped = dropped,
			 cols_norm = cols_norm2, cols_tum_kept = keep_tum_final)
}

find_cluster_specific_hyper <- function(
	beta_mat,
	cluster_df,
	hyper_cutoff = 0.7,
	min_frac_in	= 1/3,
	max_frac_out = 0.1,
	verbose			= TRUE
) {
	stopifnot(all(c("sample", "cluster") %in% names(cluster_df)))
	keep_samps <- intersect(as.character(cluster_df$sample), colnames(beta_mat))

	cluster_df2 <- cluster_df[match(keep_samps, cluster_df$sample), , drop = FALSE]
	beta_mat2	 <- beta_mat[, keep_samps, drop = FALSE]

	do.call(rbind, lapply(sort(unique(cluster_df2$cluster)), function(cl) {
		in_s	<- cluster_df2$sample[cluster_df2$cluster == cl]
		out_s <- cluster_df2$sample[cluster_df2$cluster != cl]
	if (!length(in_s) || !length(out_s))
	return(data.frame(CpG=character(0), cluster=integer(0),
			frac_in=numeric(0), frac_out=numeric(0)))
	fi	<- rowMeans(beta_mat2[, in_s,	drop=FALSE] >= hyper_cutoff, na.rm=TRUE)
	fo	<- rowMeans(beta_mat2[, out_s, drop=FALSE] >= hyper_cutoff, na.rm=TRUE)
	ok	<- !is.na(fi) & !is.na(fo) & fi >= min_frac_in & fo <= max_frac_out
	data.frame(CpG=rownames(beta_mat2)[ok], cluster=rep(cl, sum(ok)),
		frac_in=fi[ok], frac_out=fo[ok])
	}))
}

find_cluster_specific_hypo <- function(
	beta_mat,
	cluster_df,
	hypo_cutoff	= 0.7,
	min_frac_in	= 1/3,
	max_frac_out = 0.1
) {
	stopifnot(all(c("sample", "cluster") %in% names(cluster_df)))
	beta_df <- as.data.frame(beta_mat, stringsAsFactors = FALSE)
	dmr_names <- beta_df$DMR;	beta_df$DMR <- NULL
	keep_samps	<- intersect(cluster_df$sample, colnames(beta_df))
	cluster_df2 <- cluster_df[match(keep_samps, cluster_df$sample), , drop = FALSE]
	num_mat <- as.matrix(beta_df[, keep_samps, drop = FALSE])
	mode(num_mat) <- "numeric";	rownames(num_mat) <- dmr_names

	do.call(rbind, lapply(sort(unique(cluster_df2$cluster)), function(cl) {
		in_s <- cluster_df2$sample[cluster_df2$cluster == cl]
		out_s <- cluster_df2$sample[cluster_df2$cluster != cl]
		fi <- rowMeans(num_mat[, in_s,	drop=FALSE] <= hypo_cutoff, na.rm=TRUE)
		fo <- rowMeans(num_mat[, out_s, drop=FALSE] <= hypo_cutoff, na.rm=TRUE)
	ok <- !is.na(fi) & !is.na(fo) & fi >= min_frac_in & fo <= max_frac_out
	data.frame(DMR=rownames(num_mat)[ok], cluster=rep(cl, sum(ok)),
			frac_in=fi[ok], frac_out=fo[ok])
	}))
}

summarize_clusters <- function(
	beta_mat,
	cluster_df,
	hypo_cutoff	= 0.5,
	min_frac_in	= 1/3,
	max_frac_out = 1
) {
	beta_df <- as.data.frame(beta_mat, stringsAsFactors = FALSE)
	stopifnot("DMR" %in% colnames(beta_df))
	dmr_names <- as.character(beta_df$DMR);	beta_df$DMR <- NULL
	keep_samps <- intersect(cluster_df$sample, colnames(beta_df))
	cluster_df2 <- cluster_df[match(keep_samps, cluster_df$sample), , drop = FALSE]
	num_mat <- as.matrix(beta_df[, keep_samps, drop = FALSE])
	mode(num_mat) <- "numeric";	rownames(num_mat) <- dmr_names

	dmr_table <- do.call(rbind, lapply(sort(unique(cluster_df2$cluster)), function(cl) {
		in_s <- cluster_df2$sample[cluster_df2$cluster == cl]
		out_s <- cluster_df2$sample[cluster_df2$cluster != cl]
		fi	<- rowMeans(num_mat[, in_s,	drop=FALSE] <= hypo_cutoff, na.rm=TRUE)
 		fo	<- rowMeans(num_mat[, out_s, drop=FALSE] <= hypo_cutoff, na.rm=TRUE)
		ok	<- !is.na(fi) & !is.na(fo) & fi >= min_frac_in & fo <= max_frac_out
	if (!any(ok)) return(data.frame(DMR=character(0), cluster=character(0),
																		frac_in=numeric(0), frac_out=numeric(0)))
	data.frame(DMR=rownames(num_mat)[ok], cluster=as.character(cl), frac_in=fi[ok], frac_out=fo[ok])
	}))

	cluster_summary <- dmr_table %>%
		group_by(cluster) %>%
		summarize(n_DMRs = n(),
							pct_of_total = 100 * n_DMRs / nrow(num_mat),
							mean_frac_in = mean(frac_in),
							mean_frac_out = mean(frac_out),
							.groups = "drop") %>%
		arrange(cluster)

	list(dmr_table = dmr_table, cluster_summary = cluster_summary)
}

write_cluster_beds <- function(res_df, cpg_bed, prefix, id_col = "CpG") {
	for (cl in unique(res_df$cluster)) {
		sub <- res_df[res_df$cluster == cl, ]
		bed <- merge(sub, cpg_bed, by.x = id_col, by.y = id_col)
		bed <- bed[, c("chr", "start", "end", id_col, "frac_in", "frac_out")]
		write.table(bed, paste0(prefix, "_cluster", cl, ".bed"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
	}
}

bar_theme_bold <- theme_minimal(base_size = 14) +
	theme(
	axis.text = element_text(size = 14, face = "bold", color = "black"),
	axis.title = element_text(size = 14, face = "bold", color = "black"),
	plot.title = element_text(size = 14, face = "bold", color = "black", hjust = 0.5),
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

plot_frac_by_cluster <- function(cluster_summary, cols = NULL, ylimit = NULL) {
	df	<- mutate(cluster_summary, cluster = as.character(cluster))
	col <- intersect(c("pct_of_total", "mean_frac_in"), names(df))[1]
	y <- if (col == "pct_of_total") df[[col]] else df[[col]] * 100
	p <- ggplot(data.frame(cluster = df$cluster, y = y),
		aes(x = factor(cluster), y = y, fill = factor(cluster))) +
	geom_col() +
	labs(x = "Cluster", y = "% of DMRs hypo in ≥1/3 of cluster samples",
	title = "Fraction of hypomethylated DMRs by Cluster", fill = "Cluster") +
	bar_theme_bold
	if (!is.null(cols))	 p <- p + scale_fill_manual(values = cols)
	if (!is.null(ylimit)) p <- p + scale_y_continuous(limits = c(0, ylimit), expand = c(0, 0))
	p
}

plot_mean_methylation <- function(cluster_summary, cols = NULL) {
	p <- ggplot(cluster_summary,
		aes(x = factor(cluster), y = mean_frac_in, fill = factor(cluster))) +
		geom_col() +
		labs(x = "Cluster", y = "Mean fraction hypo", title = "Mean methylation per cluster") +
		bar_theme_bold
if (!is.null(cols)) p <- p + scale_fill_manual(values = cols)
p
}


clinical_metrics <- read.delim(
"/project2/rhie_130/suhn/claireas/FFPE_Project/scripts/clinicopathological.variables.tsv"
)
clinical_metrics$method <- c(rep("Array", 70), rep("WGBS", 167))


filelist.tumor <- readLines("/project2/rhie_130/suhn/claireas/FFPE_Project/scripts/Figure_5/FFPE.WGBS.samples.txt")
all.tumor.numeric.matrix.all.WGBS <- get_matrix_numeric_keepna(get_matrix(filelist.tumor))


## DMR / array methylation matrices
hyper_5k <- read.delim("/project2/rhie_130/suhn/claireas/FFPE_Project/scripts/Figure_3/hypermethylated_5k_array_comp.all.tsv")
hypo_5k	 <- read.delim("/project2/rhie_130/suhn/claireas/FFPE_Project/scripts/Figure_3/hypomethylated_5k_array_comp.all.tsv")
hyper_all <- read.delim("/project2/rhie_130/suhn/claireas/FFPE_Project/scripts/Figure_3/hypermethylated_all_array_comp.all.tsv")
hypo_all <- read.delim("/project2/rhie_130/suhn/claireas/FFPE_Project/scripts/Figure_3/hypomethylated_all_array_comp.all.tsv")

for (obj in c("hyper_5k", "hypo_5k", "hyper_all", "hypo_all"))
	assign(obj, `names<-`(get(obj), gsub(".", "-", names(get(obj)), fixed = TRUE)))

## CpG manifest for BED output
cpg_bed <- read.delim("/project2/rhie_130/suhn/claireas/FFPE_Project/scripts/EPIC+.hg38.manifest.removedprobeid.tsv")
colnames(cpg_bed)[c(1:3, 9)] <- c("chr", "start", "end", "CpG")


## hypermethylated: WGBS-preferred prep from full array-comp matrix
prep<- prep_keep_wgbs_when_paired(hyper_all, clinical_metrics, prefer_wgbs_when_paired = TRUE)

mat_hyper5k_clean<- prep$x

## hypermethylated: dichotomize at beta > 0.3
hyper_5k_nonorm	<- mat_hyper5k_clean[, !grepl("RED", colnames(mat_hyper5k_clean))]
hyper_5k_cat <- ifelse(hyper_5k > 0.3, 1, 0)	 # full matrix, used for Supp Fig 3A

## hypomethylated: dichotomize at beta < 0.7
hypo_5k_cat <- ifelse(hypo_5k < 0.7, 0, 1)

## DMR_matrix_5k: variant 5k hypomethylated region matrix
filelist.tumor.dmr <- readLines("/project2/rhie_130/suhn/claireas/FFPE_Project/scripts/Figure_4/DMR.filelist.txt")
DMR_matrix <- get_matrix_DMR(filelist.tumor.dmr)
dmr.coords.FFPE <- DMR_matrix[, c(1:4)]
coord_cols <- c("DMR","chr","start","end")

value_cols <- setdiff(names(DMR_matrix), coord_cols)
DMR_matrix[, (value_cols) := lapply(.SD, as.numeric), .SDcols = value_cols]
DMR_matrix[, na_count := rowSums(is.na(.SD)), .SDcols = value_cols]
DMR_matrix <- na.omit(DMR_matrix)

tumor_mat <- DMR_matrix[, 5:75] %>%
  dplyr::select(-contains("Red"))

normal_mat <- DMR_matrix[, 5:75] %>%
  dplyr::select(contains("Red"))

mean_tumor <- rowMeans(tumor_mat, na.rm = TRUE)
mean_normal <- rowMeans(normal_mat, na.rm = TRUE)

DMR_matrix$meanDiff <- mean_tumor - mean_normal
DMR_matrix$variance <- apply(tumor_mat, 1, var, na.rm = TRUE)

DMR_matrix_filtered <- DMR_matrix %>%
  dplyr::filter(meanDiff < 0) %>% 
  dplyr::arrange(desc(variance))

DMR_matrix_5k <- head(DMR_matrix_filtered, 5000)






