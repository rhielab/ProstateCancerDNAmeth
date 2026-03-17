library(pheatmap)
library(fastcluster)
library(dplyr)
library(stringr)
library(RColorBrewer)
library(grid)
library(readr)
library(tibble)

plot_normals_vs_tumors <- function(
	x,
	clinical_metrics,
	normal_regex = "(?i)red",
	id_col = "ARRAY_SAMPLES",
	row_order = NULL,
	tumor_order = NULL,
	normal_order = NULL,
	col_order = NULL,
	cluster_rows = TRUE,
	cluster_normals = TRUE,
	metric = c("euclidean", "correlation"),
	linkage = c("ward.D2", "average", "complete", "single"),
	k_col = 4,
	tumor_cluster = NULL,
	row_cluster = NULL,
	use_precomputed_col_clusters = FALSE,
	extra_cluster_df = NULL,
	extra_cluster_name = "ExtraCluster",
	extra_sample_col = "sample",
	extra_cluster_col = "cluster",
	normalize_id = NULL,
	drop_repeat_id_block = FALSE,
	id_block_regex = "(?i)(ID\\d+)[_-]([A-Z]\\d+)[_-]([A-Z]{3})(?:[-_]\\d{8})?$",
	prefer_method_on_dupe = "WGBS",
	keep_repeat = c("first", "last"),
	method_col = "method",
	heatmap_colors = c("rainbow", "grey"),
	out_prefix = "normals_vs_tumors",
	width = 12,
	height = 6,
	dpi = 300,
	age_col = "Age",
	verbose = TRUE,
	rename_columns = TRUE
) {
	keep_repeat    <- match.arg(keep_repeat)
	metric         <- match.arg(metric)
	linkage        <- match.arg(linkage)
	heatmap_colors <- match.arg(heatmap_colors)

	if (!is.null(extra_cluster_df)) {
		stopifnot(
			is.data.frame(extra_cluster_df),
			all(c(extra_sample_col, extra_cluster_col) %in% names(extra_cluster_df))
		)
		extra_cluster_df <- extra_cluster_df %>%
			transmute(
				sample_raw = as.character(.data[[extra_sample_col]]),
				extra_cluster = as.character(.data[[extra_cluster_col]])
			) %>%
			distinct(sample_raw, .keep_all = TRUE)
	}

	if (inherits(x, "data.table")) x <- as.data.frame(x)
	if (!is.matrix(x)) {
		if (!is.numeric(x[[1]]) && !is.integer(x[[1]])) {
			rn <- x[[1]]; x <- x[, -1, drop = FALSE]; rownames(x) <- rn
		}
		x[] <- lapply(x, function(col) {
			if (is.character(col)) col[col %in% c(".", "", "NA")] <- NA
			suppressWarnings(as.numeric(col))
		})
		x <- as.matrix(x)
	}
	storage.mode(x) <- "numeric"
	if (is.null(rownames(x)) || anyNA(rownames(x)) || any(rownames(x) == ""))
		rownames(x) <- paste0("CpG_", seq_len(nrow(x)))

	is_normal     <- grepl(normal_regex, colnames(x), perl = TRUE)
	cols_norm_all <- colnames(x)[is_normal]
	cols_tum_all  <- colnames(x)[!is_normal]
	if (!length(cols_tum_all))  stop("No tumor columns detected.")
	if (!id_col %in% names(clinical_metrics)) stop("id_col not found in clinical_metrics.")

	clinical_metrics[] <- lapply(clinical_metrics,
		function(v) if (is.factor(v)) as.character(v) else v)
	keep_tum <- intersect(cols_tum_all, clinical_metrics[[id_col]])
	if (length(keep_tum) < 2) stop("Too few tumor columns after aligning to clinical_metrics.")

	clin0 <- clinical_metrics[match(keep_tum, clinical_metrics[[id_col]]), , drop = FALSE]
	rownames(clin0) <- clin0[[id_col]]

	infer_method <- function(id) {
		u <- toupper(as.character(id))
		case_when(
			str_detect(u, "(WGBS|TGB|TGR|TBK|RED)") ~ "WGBS",
			str_detect(u, "(TBL|ARRAY)")             ~ "Array",
			TRUE ~ NA_character_
		)
	}

	if (method_col %in% names(clin0)) {
		clin0$method <- as.character(clin0[[method_col]])
	} else {
		clin0$method <- infer_method(clin0[[id_col]])
	}
	na_m <- is.na(clin0$method)
	if (any(na_m)) clin0$method[na_m] <- infer_method(clin0[[id_col]])[na_m]
	clin0$method <- factor(clin0$method, levels = c("Array", "WGBS"))

	dropped <- character(0)
	if (drop_repeat_id_block) {
		extract_key <- function(id) {
			m <- str_match(as.character(id), id_block_regex)
			ifelse(
				!is.na(m[, 2]) & !is.na(m[, 3]) & !is.na(m[, 4]),
				paste0(toupper(m[, 2]), "_", toupper(m[, 3]), "_", toupper(m[, 4])),
				NA_character_
			)
		}
		clin0$key <- extract_key(clin0[[id_col]])
		keep_idx  <- rep(TRUE, nrow(clin0))
		for (k in unique(na.omit(clin0$key))) {
			g <- which(clin0$key == k)
			if (any(clin0$method[g] == prefer_method_on_dupe, na.rm = TRUE))
				keep_idx[g[clin0$method[g] != prefer_method_on_dupe]] <- FALSE
		}
		dropped  <- clin0[[id_col]][!keep_idx]
		clin0    <- clin0[keep_idx, , drop = FALSE]
		keep_tum <- clin0[[id_col]]
		if (verbose)
			message("Dropped ", length(dropped), " duplicate samples: ",
				paste(dropped, collapse = ", "))
	}

	if (!is.null(row_order)) {
		keep_rows <- intersect(row_order, rownames(x))
		if (length(keep_rows) < 2) stop("row_order matched <2 rows in x.")
		x <- x[keep_rows, , drop = FALSE]
	}

	Xn <- x[, cols_norm_all, drop = FALSE]
	Xt <- x[, keep_tum,      drop = FALSE]
	if (anyDuplicated(colnames(Xt))) colnames(Xt) <- make.unique(colnames(Xt))
	if (anyDuplicated(colnames(Xn))) colnames(Xn) <- make.unique(colnames(Xn))

	if (rename_columns && ncol(Xn) > 0) {
		cm   <- clinical_metrics
		vals <- as.character(cm[[id_col]])

		strip_date <- function(s) gsub("[-_]\\d{8}.*$", "", s)
		nopunct    <- function(s) gsub("[-_.]", "", s)

		match_idx <- vapply(cols_norm_all, function(cn) {
			idx <- which(!is.na(vals) & vals == cn)
			if (!length(idx)) idx <- which(!is.na(vals) & gsub("-", "_", vals) == cn)
			if (!length(idx)) idx <- which(!is.na(vals) & gsub("_", "-", vals) == cn)
			if (!length(idx)) idx <- which(strip_date(vals) == strip_date(cn))
			if (!length(idx)) idx <- which(nopunct(vals) == nopunct(cn))
			if (length(idx)) idx[1] else NA_integer_
		}, integer(1))

		tokens <- vapply(seq_along(cols_norm_all), function(i) {
			ri <- match_idx[i]
			if (!is.na(ri)) {
				t <- str_extract(as.character(vals[ri]), "ID\\d+")
				if (!is.na(t) && nzchar(t)) return(t)
			}
			t2 <- str_extract(cols_norm_all[i], "ID\\d+")
			if (!is.na(t2) && nzchar(t2)) return(t2)
			cols_norm_all[i]
		}, character(1))

		heuristic   <- ifelse(grepl("-", cols_norm_all), "Array",
			ifelse(grepl("_", cols_norm_all), "WGBS", NA_character_))
		clin_method <- rep(NA_character_, length(cols_norm_all))
		if ("method" %in% names(cm)) {
			ok <- which(!is.na(match_idx))
			if (length(ok)) clin_method[ok] <- as.character(cm$method[match_idx[ok]])
		}
		final_method <- clin_method
		final_method[!is.na(heuristic)] <- heuristic[!is.na(heuristic)]
		final_method[is.na(final_method)] <- "Unknown"

		normal_new <- paste0(tokens, " Normal")
		if (any(duplicated(normal_new)))
			normal_new <- paste0(normal_new, " (", final_method, ")")
		colnames(Xn) <- make.unique(normal_new)

		if (verbose) {
			diag_df <- data.frame(
				original = cols_norm_all,
				matched_clinical = ifelse(is.na(match_idx), NA, vals[match_idx]),
				final_method = final_method,
				label = colnames(Xn),
				stringsAsFactors = FALSE
			)
			print(head(diag_df, 50))
		}
	}

	if (rename_columns && "True_Name" %in% names(clin0)) {
		base_names  <- as.character(clin0$True_Name[match(keep_tum, clin0[[id_col]])])
		platforms   <- ifelse(grepl("_", keep_tum), "WGBS",
			ifelse(grepl("-", keep_tum), "Array", "Unknown"))
		final_names <- base_names
		if (any(duplicated(base_names)))
			final_names <- paste0(base_names, " (", platforms, ")")
		colnames(Xt) <- make.unique(final_names)
	}

	clin <- clin0[match(keep_tum, clin0[[id_col]]), , drop = FALSE]
	rownames(clin) <- colnames(Xt)

	normalize_erg <- function(v) {
		v0 <- str_trim(tolower(as.character(v)))
		factor(case_when(
			v0 %in% c("neg", "both neg")                                      ~ "Negative",
			v0 %in% c("pos", "weak pos")                                      ~ "Positive",
			v0 %in% c("focally pos", "weak focal pos", "weak focal positive") ~ "Focal Positive",
			v0 == "nd"                                                         ~ "ND",
			v0 %in% c("n/a", "na")                                            ~ "N/A",
			TRUE ~ "ND"
		), levels = c("Negative", "Focal Positive", "Positive", "ND", "N/A"))
	}
	if ("ERG_IHC" %in% names(clin)) clin$ERG_clean <- normalize_erg(clin$ERG_IHC)

	make_age_cat <- function(v) {
		n <- suppressWarnings(as.numeric(as.character(v)))
		factor(case_when(
			is.na(n) ~ NA_character_,
			n < 55   ~ "< 55 yo",
			n <= 60  ~ "55 - 60 yo ",
			n <= 65  ~ "61 - 65 yo",
			n <= 70  ~ " 66 - 70 yo",
			n > 70   ~ "> 70 yo ",
			TRUE     ~ NA_character_
		), levels = c("< 55 yo", "55 - 60 yo ", "61 - 65 yo", " 66 - 70 yo", "> 70 yo "))
	}
	clin$AgeCat <- if (age_col %in% names(clin)) make_age_cat(clin[[age_col]]) else
		factor(NA_character_, levels = c("< 55 yo", "55 - 60 yo ", "61 - 65 yo", " 66 - 70 yo", "> 70 yo "))

	normalize_pair <- function(id) {
		s <- toupper(trimws(as.character(id)))
		s <- str_replace(s,     "[-_]\\d{8}(?:[._-].*)?$", "")
		s <- str_replace_all(s, "(?:^|[_-])(ARRAY|WGBS|TBL|TGB|TGR|TBK|RED|BLK)(?:$|[_-])", "_")
		s <- str_replace(s,     "(?:^|[_-])[A-Z]\\d{1,2}(?:$|[_-])", "_")
		s <- str_replace_all(s, "[^A-Z0-9]+", "_")
		s <- str_replace_all(s, "_+", "_")
		s <- str_replace_all(s, "^_|_$", "")
		str_extract(s, "ID\\d+")
	}
	clin$PairID <- normalize_pair(clin[[id_col]])
	dup_ids     <- names(which(table(clin$PairID) >= 2))
	clin$SameID <- factor(ifelse(clin$PairID %in% dup_ids, clin$PairID, NA))

	pair_has_both <- tapply(clin$method, clin$PairID,
		function(v) length(unique(na.omit(v))) >= 2)
	both_pairs    <- names(pair_has_both)[pair_has_both]
	clin$PairedFlag <- factor(
		ifelse(clin$PairID %in% both_pairs, "WGBS+Array", "Single"),
		levels = c("WGBS+Array", "Single")
	)

	use_clustering <- is.null(col_order) && is.null(tumor_order) && is.null(normal_order)

	if (!is.null(col_order)) {
		ord_cols <- intersect(col_order, colnames(x))
		if (length(ord_cols) < 2) stop("col_order matched <2 columns.")
		ord_norm <- intersect(cols_norm_all, ord_cols)
		ord_tum  <- intersect(colnames(Xt),  ord_cols)
		Xc <- x[, ord_cols, drop = FALSE]
	} else {
		if (!is.null(normal_order)) {
			ord_norm <- intersect(normal_order, colnames(Xn))
		} else if (use_clustering && cluster_normals && ncol(Xn) >= 2) {
			dN      <- if (metric == "euclidean") dist(t(Xn)) else
				as.dist(1 - pmax(pmin(cor(Xn, use = "pairwise.complete.obs"), 1), -1))
			hc_norm <- fastcluster::hclust(dN, method = linkage)
			ord_norm <- colnames(Xn)[hc_norm$order]
		} else {
			ord_norm <- colnames(Xn)
		}

		if (!is.null(tumor_order)) {
			ord_tum <- intersect(tumor_order, colnames(Xt))
		} else if (use_clustering) {
			dT     <- if (metric == "euclidean") dist(t(Xt)) else
				as.dist(1 - pmax(pmin(cor(Xt, use = "pairwise.complete.obs"), 1), -1))
			hc_tum <- fastcluster::hclust(dT, method = linkage)
			ord_tum <- colnames(Xt)[hc_tum$order]
		} else {
			ord_tum <- colnames(Xt)
		}
		Xc <- cbind(Xn[, ord_norm, drop = FALSE], Xt[, ord_tum, drop = FALSE])
	}

	if (use_clustering && cluster_rows && ncol(Xt) >= 2 && is.null(row_order)) {
		d_rows <- if (metric == "euclidean") dist(Xt) else
			as.dist(1 - pmax(pmin(cor(t(Xt), use = "pairwise.complete.obs"), 1), -1))
		d_rows[!is.finite(d_rows)] <- 0
		hc_rows <- fastcluster::hclust(d_rows, method = linkage)
		Xc <- Xc[hc_rows$order, , drop = FALSE]
	}

	tum_clusters <- NULL
	if (use_precomputed_col_clusters && !is.null(tumor_cluster)) {
		tc <- if (is.data.frame(tumor_cluster))
			setNames(tumor_cluster$cluster, tumor_cluster$sample) else tumor_cluster
		tum_clusters <- tc[ord_tum]
	} else if (use_clustering && is.null(tumor_cluster)) {
		if (exists("hc_tum")) {
			k_col        <- max(2, min(k_col, length(ord_tum)))
			tum_clusters <- cutree(hc_tum, k = k_col)[ord_tum]
			tum_clusters <- match(tum_clusters, unique(tum_clusters))
			names(tum_clusters) <- ord_tum
		}
	} else if (!is.null(tumor_cluster)) {
		tc <- if (is.data.frame(tumor_cluster))
			setNames(tumor_cluster$cluster, tumor_cluster$sample) else tumor_cluster
		tum_clusters <- tc[ord_tum]
	}

	if (!is.null(tum_clusters)) {
		cluster_membership <- tibble(
			sample = names(tum_clusters),
			cluster = as.character(tum_clusters)
		) %>% arrange(cluster, sample)
		write_tsv(cluster_membership, paste0(out_prefix, "_hc_clusters.tsv"))
		if (verbose) {
			message("Tumor cluster membership:")
			print(split(cluster_membership$sample, cluster_membership$cluster))
		}
	}

	nC <- ncol(Xc)
	ann_col <- data.frame(
		Cluster = rep(NA_character_, nC),
		SameID = rep(NA_character_, nC),
		Paired = rep(NA_character_, nC),
		Method = rep(NA_character_, nC),
		RP_GS = rep(NA_character_, nC),
		GS_Patient = rep(NA_character_, nC),
		ERG = rep(NA_character_, nC),
		Race = rep(NA_character_, nC),
		AgeCat = rep(NA_character_, nC),
		row.names = colnames(Xc), check.names = FALSE
	)
	tum_pos <- match(ord_tum, colnames(Xc))
	put <- function(field, vec) ann_col[[field]][tum_pos] <<- as.character(vec)

	if (!is.null(tum_clusters))                                put("Cluster",    tum_clusters)
	put("SameID",    clin[ord_tum, "SameID"])
	put("Paired",    clin[ord_tum, "PairedFlag"])
	put("Method",    clin[ord_tum, "method"])
	if ("RP_GS_for_marked_extracted_region" %in% names(clin)) put("RP_GS",      clin[ord_tum, "RP_GS_for_marked_extracted_region"])
	if ("RP_GS_for_patient_level" %in% names(clin))           put("GS_Patient", clin[ord_tum, "RP_GS_for_patient_level"])
	if ("ERG_clean" %in% names(clin))                         put("ERG",        clin[ord_tum, "ERG_clean"])
	else if ("ERG" %in% names(clin))                          put("ERG",        clin[ord_tum, "ERG"])
	if ("Race" %in% names(clin))                              put("Race",       clin[ord_tum, "Race"])
	put("AgeCat", clin[ord_tum, "AgeCat"])

	if (!is.null(extra_cluster_df)) {
		ann_col[[extra_cluster_name]] <- NA_character_

		tum_key   <- ord_tum
		extra_key <- extra_cluster_df$sample_raw
		if (!is.null(normalize_id)) {
			tum_key   <- normalize_id(tum_key)
			extra_key <- normalize_id(extra_key)
		}

		extra_named <- setNames(extra_cluster_df$extra_cluster, extra_key)
		ann_col[[extra_cluster_name]][tum_pos] <- unname(extra_named[tum_key])

		miss <- sum(is.na(ann_col[[extra_cluster_name]][tum_pos]))
		if (miss > 0 && verbose) {
			message("[", extra_cluster_name, "] No match for ", miss, " tumor samples:")
			print(head(ord_tum[is.na(ann_col[[extra_cluster_name]][tum_pos])], 10))
		}

		ann_col <- ann_col[, c("Cluster", extra_cluster_name,
			setdiff(names(ann_col), c("Cluster", extra_cluster_name))),
			drop = FALSE]
	}

	ann_row  <- NULL
	row_cols <- NULL
	if (!is.null(row_cluster)) {
		rc  <- if (is.data.frame(row_cluster))
			setNames(row_cluster$cluster, row_cluster$CpG) else row_cluster
		ann_row <- data.frame(CpG_Cluster = as.character(rc[rownames(Xc)]),
			row.names = rownames(Xc), check.names = FALSE)
		lv <- sort(unique(na.omit(ann_row$CpG_Cluster)))
		if (length(lv))
			row_cols <- setNames(colorRampPalette(brewer.pal(8, "Set1"))(length(lv)), lv)
	}

	race_cols <- c("AA" = "black", "EA" = "orange")
	erg_cols  <- c("Focal Positive" = "bisque", "Negative" = "coral1",
		"Positive" = "lightgreen", "ND" = "#BDBDBD", "N/A" = "#E0E0E0")
	gg7 <- c("Normal" = "#8ED1C6", "3+3" = "#7FB97F", "3+4" = "#F3CA5B",
		"4+3" = "#E6943E",   "4+4" = "#D04E4E", "4+5" = "#B52A2A",
		"5+4" = "#7A1A1A",   "5+5" = "#3E0E0E")
	method_cols <- c("Array" = "#F4A9A8", "WGBS" = "#89CFF0")
	age_lvls    <- c("< 55 yo", "55 - 60 yo ", "61 - 65 yo", " 66 - 70 yo", "> 70 yo ")
	age_cols    <- setNames(colorRampPalette(c("#efedf5", "#3f007d"))(length(age_lvls)), age_lvls)

	present <- function(v, pal) pal[intersect(names(pal), na.omit(unique(as.character(v))))]

	ann_col$Race <- recode(as.character(ann_col$Race), B = "AA", W = "EA")

	ann_plot <- ann_col
	colnames(ann_plot)[colnames(ann_plot) == "SameID"]     <- "Same ID"
	colnames(ann_plot)[colnames(ann_plot) == "RP_GS"]      <- "Region Gleason Pattern"
	colnames(ann_plot)[colnames(ann_plot) == "GS_Patient"] <- "Patient Gleason Score"
	colnames(ann_plot)[colnames(ann_plot) == "ERG"]        <- "ERG Status"
	colnames(ann_plot)[colnames(ann_plot) == "Race"]       <- "Self-reported race"
	colnames(ann_plot)[colnames(ann_plot) == "AgeCat"]     <- "Age Category"

	clv    <- sort(unique(na.omit(ann_col$Cluster)))
	slv    <- sort(unique(na.omit(as.character(ann_col$SameID))))
	ext_lv <- if (!is.null(extra_cluster_df)) sort(unique(na.omit(ann_col[[extra_cluster_name]]))) else NULL

	ann_colors <- list(
		Cluster = if (length(clv)) setNames(colorRampPalette(brewer.pal(8, "Set2"))(length(clv)), clv) else NULL,
		`Same ID` = if (length(slv)) setNames(colorRampPalette(brewer.pal(12, "Set3"))(max(3, length(slv))), slv) else NULL,
		Paired = present(ann_col$Paired,     c("WGBS+Array" = "#33a02c", "Single" = "#bdbdbd")),
		Method = present(ann_col$Method,     method_cols),
		`Region Gleason Pattern` = present(ann_col$RP_GS,      gg7),
		`Patient Gleason Score` = present(ann_col$GS_Patient, gg7),
		`ERG Status` = present(ann_col$ERG,        erg_cols),
		`Self-reported race` = present(ann_col$Race,       race_cols),
		`Age Category` = present(ann_col$AgeCat,     age_cols)
	)
	if (!is.null(ext_lv) && length(ext_lv) > 0)
		ann_colors[[extra_cluster_name]] <- setNames(
			colorRampPalette(brewer.pal(8, "Dark2"))(length(ext_lv)), ext_lv)
	if (!is.null(row_cols)) ann_colors$CpG_Cluster <- row_cols
	ann_colors <- Filter(function(z) !is.null(z) && length(z) > 0, ann_colors)

	Xc <- Xc[rowSums(!is.na(Xc)) > 0, , drop = FALSE]
	if (!is.null(ann_row)) ann_row <- ann_row[rownames(Xc), , drop = FALSE]

	hm_cols <- if (heatmap_colors == "rainbow")
		colorRampPalette(c("#0000FF", "#00FFFF", "#FFFF00", "#FF0000"))(200)
	else c("lightgrey", "black")

	ht <- pheatmap::pheatmap(
		Xc,
		cluster_rows = FALSE,
		cluster_cols = FALSE,
		annotation_col = ann_plot,
		annotation_row = ann_row,
		annotation_colors = ann_colors,
		color = hm_cols,
		gaps_col = if (length(ord_norm)) length(ord_norm) else NULL,
		show_colnames = TRUE,
		angle_col = 90,
		fontsize_col = 6,
		show_rownames = FALSE,
		border_color = NA,
		silent = TRUE
	)

	if (use_clustering && (exists("hc_norm") || exists("hc_tum"))) {
		plot_dendros <- function() {
			op <- par(no.readonly = TRUE); on.exit(par(op))
			par(mfrow = c(1, 2), mar = c(10, 3, 2, 1))
			if (exists("hc_norm") && !is.null(hc_norm)) {
				plot(hc_norm, main = "Normals", xlab = "", sub = "", cex = 0.55, hang = -1)
			} else {
				plot.new(); title("Normals"); text(0.5, 0.5, "< 2 normals")
			}
			par(mar = c(10, 3, 2, 1))
			if (exists("hc_tum"))
				plot(hc_tum, main = "Tumors", xlab = "", sub = "", cex = 0.55, hang = -1)
		}
		pdf(paste0(out_prefix, "_dendrograms.pdf"), width = width, height = height)
		plot_dendros(); dev.off()
		png(paste0(out_prefix, "_dendrograms.png"), width = width, height = height,
			units = "in", res = dpi)
		plot_dendros(); dev.off()
		if (verbose) message("Saved dendrograms.")
	}

	for (ext in c("png", "pdf")) {
		f <- paste0(out_prefix, ".", ext)
		if (ext == "png") png(f, width = width, height = height, units = "in", res = dpi)
		else              pdf(f, width = width, height = height)
		grid.newpage(); grid.draw(ht$gtable)
		dev.off()
	}
	if (verbose) message("Saved: ", out_prefix, ".png / .pdf")

	invisible(list(
		heatmap = ht,
		order = list(rows = rownames(Xc), normals = ord_norm, tumors = ord_tum),
		annotations_col = ann_col,
		annotations_row = ann_row,
		tumor_cluster_membership = if (!is.null(tum_clusters)) cluster_membership else NULL,
		dropped_duplicates = dropped
	))
}


plot_cluster_enrichment_tiles <- function(
	heatmap_result,
	clinical_metrics,
	id_col = "ARRAY_SAMPLES",
	vars = c("ERG_IHC", "ERG", "Race", "RP_GG",
		"RP_GS_for_marked_extracted_region",
		"RP_GS_for_patient_level", "PairedFlag", "method"),
	cluster_membership = NULL,
	hc = NULL,
	k = NULL,
	out_prefix = "cluster_enrichment",
	width = 10,
	height = 7,
	dpi = 300,
	min_count_to_plot = 1,
	use_fisher = TRUE,
	pseudocount = 0.5,
	cap_log2oe = 3,
	verbose = TRUE
) {
	if (is.null(cluster_membership) && !is.null(heatmap_result$tumor_cluster_membership))
		cluster_membership <- heatmap_result$tumor_cluster_membership
	if (is.null(cluster_membership)) {
		if (is.null(hc) && !is.null(heatmap_result$hc_tum)) hc <- heatmap_result$hc_tum
		if (is.null(hc) || is.null(k)) stop("Need cluster_membership OR (hc + k).")
		cl <- stats::cutree(hc, k = k)
		cluster_membership <- data.frame(
			sample = names(cl),
			cluster = as.integer(cl),
			stringsAsFactors = FALSE
		)
	} else {
		if (!all(c("sample", "cluster") %in% names(cluster_membership)))
			stop("cluster_membership must have columns: sample, cluster")
		cluster_membership$cluster <- as.integer(cluster_membership$cluster)
	}

	if (!id_col %in% names(clinical_metrics)) stop("id_col not found: ", id_col)
	clin <- clinical_metrics
	rownames(clin) <- as.character(clin[[id_col]])

	samp  <- as.character(cluster_membership$sample)
	clin2 <- clin[match(samp, rownames(clin)), , drop = FALSE]
	df    <- cbind(data.frame(sample = samp,
		cluster = cluster_membership$cluster,
		stringsAsFactors = FALSE), clin2)
	df <- df[!is.na(df[[id_col]]) & !is.na(df$cluster), , drop = FALSE]

	if (verbose)
		message("Matched ", nrow(df), " samples. Clusters: ",
			paste(sort(unique(df$cluster)), collapse = ", "))

	pdf_file   <- paste0(out_prefix, "_tiles.pdf")
	stats_file <- paste0(out_prefix, "_stats.tsv")
	stats_rows <- list()

	as_cat <- function(x) {
		x0 <- as.character(x)
		x0[x0 %in% c("", ".", "NA", "NaN")] <- NA
		x0
	}

	pdf(pdf_file, width = width, height = height)

	for (v in vars) {
		if (!v %in% names(df)) {
			if (verbose) message("Skip missing: ", v); next
		}
		val <- as_cat(df[[v]])
		ok  <- !is.na(val) & !is.na(df$cluster)
		if (!any(ok)) next

		cl <- df$cluster[ok]; vv <- val[ok]
		tt <- table(vv)
		keep <- vv %in% names(tt)[tt >= min_count_to_plot]
		cl <- cl[keep]; vv <- vv[keep]
		if (!length(cl)) next

		tab  <- table(cluster = cl, value = vv)
		pval <- NA_real_
		test_used <- if (use_fisher) "Fisher" else "Chi-square"
		if (use_fisher) {
			ft <- try(stats::fisher.test(tab), silent = TRUE)
			if (!inherits(ft, "try-error")) {
				pval <- ft$p.value
			} else {
				pval <- suppressWarnings(stats::chisq.test(tab))$p.value
				test_used <- "Chi-square"
			}
		} else {
			pval <- suppressWarnings(stats::chisq.test(tab))$p.value
		}

		stats_rows[[length(stats_rows) + 1]] <- data.frame(
			variable = v, test = test_used, p_value = pval,
			n = sum(tab), levels = ncol(tab), clusters = nrow(tab),
			stringsAsFactors = FALSE
		)

		tab_m <- as.matrix(tab)
		rs <- rowSums(tab_m); cs <- colSums(tab_m); N <- sum(tab_m)
		E  <- (rs %o% cs) / N
		log2oe_cap <- pmax(pmin(log2((tab_m + pseudocount) / (E + pseudocount)), cap_log2oe), -cap_log2oe)
		pct_in     <- sweep(tab_m, 1, rs, "/") * 100

		cell <- expand.grid(cluster = rownames(tab_m), value = colnames(tab_m),
			stringsAsFactors = FALSE)
		cell$n           <- as.vector(tab_m)
		cell$log2_OE_cap <- as.vector(log2oe_cap)
		cell$pct         <- as.vector(pct_in)
		cell$label       <- sprintf("%d (%.1f%%)", cell$n, cell$pct)

		desired <- c("Negative", "Focal Positive", "Positive")
		cell$value <- factor(cell$value,
			levels = c(intersect(desired, unique(cell$value)),
				sort(setdiff(unique(cell$value), desired))))
		cell$cluster_f <- factor(cell$cluster,
			levels = rev(as.character(sort(as.integer(unique(cell$cluster))))))

		g <- ggplot(cell, aes(x = value, y = cluster_f, fill = log2_OE_cap)) +
			geom_tile(color = "white", linewidth = 0.5) +
			geom_text(aes(label = label), size = 3.5, fontface = "bold", color = "black") +
			scale_fill_gradient2(low = "navyblue", mid = "white", high = "darkred",
				midpoint = 0, limits = c(-cap_log2oe, cap_log2oe),
				name = "log2(O/E)") +
			theme_minimal(base_size = 14) +
			theme(
				panel.grid = element_blank(),
				axis.title = element_blank(),
				axis.text.x = element_text(angle = 45, hjust = 1, size = 13,
					face = "bold", color = "black"),
				axis.text.y = element_text(size = 13, face = "bold", color = "black"),
				plot.title = element_text(size = 18, face = "bold", hjust = 0,
					margin = margin(b = 6)),
				plot.subtitle = element_text(size = 13, face = "bold", color = "black",
					margin = margin(b = 10)),
				legend.title = element_text(size = 13, face = "bold"),
				legend.text = element_text(size = 12, face = "bold")
			) +
			labs(
				title = paste0("Cluster vs ", v),
				subtitle = paste0(test_used, "  p = ", signif(pval, 3))
			)

		print(g)

		safe_v <- gsub("[^A-Za-z0-9]+", "_", v)
		png(paste0(out_prefix, "_tile_", safe_v, ".png"),
			width = width, height = height, units = "in", res = dpi)
		print(g); dev.off()
		write.table(cell, paste0(out_prefix, "_tile_", safe_v, ".tsv"),
			sep = "\t", quote = FALSE, row.names = FALSE)
	}

	dev.off()

	stats_df <- if (length(stats_rows)) do.call(rbind, stats_rows) else NULL
	if (!is.null(stats_df))
		write.table(stats_df, stats_file, sep = "\t", quote = FALSE, row.names = FALSE)
	if (verbose) {
		message("Saved PDF: ", normalizePath(pdf_file))
		if (file.exists(stats_file)) message("Saved stats: ", normalizePath(stats_file))
	}

	invisible(list(data = df, stats = stats_df, pdf = pdf_file, stats_tsv = stats_file))
}


plot_cluster_stacked_bars <- function(
	heatmap_result,
	clinical_metrics,
	id_col = "ARRAY_SAMPLES",
	vars = c("ERG_IHC", "RP_GS_for_marked_extracted_region", "Race"),
	cluster_membership = NULL,
	out_prefix = "cluster_enrichment",
	width = 6,
	height = 5,
	min_count_to_plot = 1,
	verbose = TRUE
) {
	var_labels <- c(
		ERG_IHC = "ERG Status",
		ERG_clean = "ERG Status",
		ERG = "ERG Status",
		RP_GS_for_marked_extracted_region = "Region Gleason Pattern",
		RP_GS_for_patient_level = "Patient Gleason Score",
		RP_GG = "Region Grade Group",
		Race = "Self-reported race",
		AgeCat = "Age Category",
		method = "Method",
		PairedFlag = "Paired"
	)

	erg_cols  <- c("Negative" = "coral1", "Focal Positive" = "bisque",
		"Positive" = "lightgreen", "ND" = "#BDBDBD", "N/A" = "#E0E0E0")
	gg7_cols  <- c("Normal" = "#8ED1C6", "3+3" = "#7FB97F", "3+4" = "#F3CA5B",
		"4+3" = "#E6943E",   "4+4" = "#D04E4E", "4+5" = "#B52A2A",
		"5+4" = "#7A1A1A",   "5+5" = "#3E0E0E")
	gg6_cols  <- c("1" = "#8ED1C6", "2" = "#7FB97F", "3" = "#E6943E",
		"4" = "#B52A2A", "5" = "#3E0E0E")
	race_cols   <- c("AA" = "black",  "EA" = "orange")
	method_cols <- c("Array" = "yellow", "WGBS" = "blue")
	paired_cols <- c("WGBS+Array" = "#33a02c", "Single" = "#bdbdbd")

	var_colors <- list(
		ERG_IHC = erg_cols,
		ERG_clean = erg_cols,
		ERG = erg_cols,
		RP_GS_for_marked_extracted_region = gg7_cols,
		RP_GS_for_patient_level = gg7_cols,
		RP_GG = gg6_cols,
		Race = race_cols,
		method = method_cols,
		PairedFlag = paired_cols
	)

	bar_theme <- theme_minimal(base_size = 14) +
		theme(
			axis.text = element_text(size = 14, face = "bold", color = "black"),
			axis.title = element_text(size = 14, face = "bold", color = "black"),
			plot.title = element_text(size = 14, face = "bold", color = "black", hjust = 0.5),
			plot.subtitle = element_text(size = 12, face = "bold", color = "black", hjust = 0.5),
			legend.text = element_text(size = 12, face = "bold", color = "black"),
			legend.title = element_text(size = 12, face = "bold", color = "black"),
			panel.background = element_rect(fill = "white"),
			panel.grid.major.y = element_line(color = "grey80"),
			panel.grid.major.x = element_blank(),
			panel.border = element_rect(linewidth = 1, color = "black", fill = NA),
			axis.ticks = element_line(linewidth = 1, color = "black"),
			axis.ticks.length = unit(0.2, "cm"),
			axis.ticks.y = element_blank()
		)

	normalize_erg <- function(v) {
		v0 <- str_trim(tolower(as.character(v)))
		case_when(
			v0 %in% c("neg", "both neg")                                      ~ "Negative",
			v0 %in% c("pos", "weak pos")                                      ~ "Positive",
			v0 %in% c("focally pos", "weak focal pos", "weak focal positive") ~ "Focal Positive",
			v0 == "nd"                                                         ~ "ND",
			v0 %in% c("n/a", "na")                                            ~ "N/A",
			is.na(v0)                                                          ~ NA_character_,
			TRUE ~ "ND"
		)
	}

	if (is.null(cluster_membership) && !is.null(heatmap_result$tumor_cluster_membership))
		cluster_membership <- heatmap_result$tumor_cluster_membership
	if (is.null(cluster_membership))
		stop("No cluster_membership found.")
	if (!all(c("sample", "cluster") %in% names(cluster_membership)))
		stop("cluster_membership needs columns: sample, cluster")
	cluster_membership$cluster <- as.integer(cluster_membership$cluster)

	if (!id_col %in% names(clinical_metrics)) stop("id_col not found: ", id_col)
	clin <- clinical_metrics
	rownames(clin) <- as.character(clin[[id_col]])

	samp  <- as.character(cluster_membership$sample)
	clin2 <- clin[match(samp, rownames(clin)), , drop = FALSE]
	df    <- cbind(data.frame(sample = samp,
		cluster = cluster_membership$cluster,
		stringsAsFactors = FALSE), clin2)
	df <- df[!is.na(df[[id_col]]) & !is.na(df$cluster), , drop = FALSE]

	if (verbose)
		message("Matched ", nrow(df), " samples. Clusters: ",
			paste(sort(unique(df$cluster)), collapse = ", "))

	pdf_file   <- paste0(out_prefix, "_stacked_bars.pdf")
	stats_file <- paste0(out_prefix, "_chisq_stats.tsv")
	stats_rows <- list()

	pdf(pdf_file, width = width, height = height)

	for (v in vars) {
		if (!v %in% names(df)) {
			if (verbose) message("Skipping (not found): ", v); next
		}

		display_name <- if (v %in% names(var_labels)) var_labels[[v]] else v

		val <- as.character(df[[v]])
		val[val %in% c("", ".", "NA", "NaN", "na")] <- NA
		if (v %in% c("ERG_IHC", "ERG", "ERG_clean")) val <- normalize_erg(val)
		if (v == "Race") val <- recode(val, "B" = "AA", "W" = "EA")

		ok  <- !is.na(val) & !is.na(df$cluster)
		cl  <- df$cluster[ok]; vv <- val[ok]
		tt  <- table(vv)
		keep <- vv %in% names(tt)[tt >= min_count_to_plot]
		cl  <- cl[keep]; vv <- vv[keep]

		if (!length(cl)) { if (verbose) message("No data for: ", v); next }

		tab  <- table(cluster = cl, value = vv)
		pval <- suppressWarnings(chisq.test(tab))$p.value
		pval_label <- if (is.na(pval)) "p = NA" else
			if (pval < 0.001) "p < 0.001" else paste0("p = ", signif(pval, 3))

		stats_rows[[length(stats_rows) + 1]] <- data.frame(
			variable = display_name, test = "Chi-square",
			p_value = pval, n = sum(tab), stringsAsFactors = FALSE
		)

		plot_df <- data.frame(cluster = cl, value = vv, stringsAsFactors = FALSE) %>%
			group_by(cluster, value) %>%
			summarise(n = n(), .groups = "drop") %>%
			group_by(cluster) %>%
			mutate(frac = n / sum(n) * 100) %>%
			ungroup()

		pal <- var_colors[[v]]
		if (!is.null(pal)) {
			lvls          <- c(intersect(names(pal), unique(plot_df$value)),
				sort(setdiff(unique(plot_df$value), names(pal))))
			plot_df$value <- factor(plot_df$value, levels = lvls)
			use_cols      <- pal[lvls]
			use_cols[is.na(use_cols)] <- "grey70"
		} else {
			lvls          <- sort(unique(plot_df$value))
			plot_df$value <- factor(plot_df$value, levels = lvls)
			use_cols      <- setNames(scales::hue_pal()(length(lvls)), lvls)
		}
		plot_df$cluster <- factor(plot_df$cluster, levels = sort(unique(plot_df$cluster)))

		g <- ggplot(plot_df, aes(x = cluster, y = frac, fill = value)) +
			geom_col(position = "stack", width = 0.7, color = "white", linewidth = 0.3) +
			scale_fill_manual(values = use_cols, name = display_name, drop = FALSE) +
			scale_y_continuous(limits = c(0, 101), expand = c(0, 0),
				labels = function(x) paste0(x, "%")) +
			labs(
				title = display_name,
				subtitle = paste0("Chi-square  ", pval_label),
				x = "Tumor Cluster",
				y = "% of cluster samples"
			) +
			bar_theme

		print(g)

		safe_v <- gsub("[^A-Za-z0-9]+", "_", v)
		ggsave(paste0(out_prefix, "_bar_", safe_v, ".pdf"), plot = g,
			width = width, height = height)
	}

	dev.off()

	stats_df <- if (length(stats_rows)) do.call(rbind, stats_rows) else NULL
	if (!is.null(stats_df))
		write.table(stats_df, stats_file, sep = "\t", quote = FALSE, row.names = FALSE)
	if (verbose) message("PDF: ", normalizePath(pdf_file))

	invisible(list(data = df, stats = stats_df))
}
