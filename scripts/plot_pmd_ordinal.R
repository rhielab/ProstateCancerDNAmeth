
## this is the real one
plot_pmd_ordinal <- function(
	pmd,
	outcome_col = "RP_GS_for_marked_extracted_region",
	covars = character(),
	matrix_obj,
	clinical_df = clinical_metrics,
	id_col = "ARRAY_SAMPLES",
	gp_levels = c("3+3","3+4","4+3","4+4","4+5","5+4","5+5"),
	gleason_pal = c(
		"Normal" = "#BDBDBD",
		"3+3" = "#4DB6AC","3+4" = "#81C784","4+3" = "#FFD54F",
		"4+4" = "#FB8C00","4+5" = "#E57373","5+4" = "#D32F2F","5+5" = "#6D4C41"
	),
	out_prefix = NULL,
	width = 6, height = 4, dpi = 300,
	maxit = 200,
	verbose = FALSE,
	# collapsing
	collapse_gs = c("none","gte_44","custom"),
	collapse_map = NULL,
	# significance bars
	add_sig_bars = TRUE,
	sig_mode = c("adjacent","all","custom"),
	sig_comparisons = NULL,
	sig_test = c("wilcox.test","t.test"),
	sig_p_adjust = "BH",
	sig_alpha = 0.05,
	sig_label = c("p.signif","p.format","p.adj"),
	sig_show_only_significant = TRUE,
	sig_use_adjusted = FALSE,
	# probability curve plot
	add_prob_plot = TRUE
) {
	library(MASS)
	library(dplyr)
	library(tidyr)
	library(ggplot2)
	library(ggpubr)

	collapse_gs <- match.arg(collapse_gs)
	sig_mode <- match.arg(sig_mode)
	sig_test <- match.arg(sig_test)
	sig_label <- match.arg(sig_label)

	stopifnot(pmd %in% rownames(matrix_obj))
	stopifnot(id_col %in% names(clinical_df))
	if (nrow(clinical_df) > 0) stopifnot(outcome_col %in% names(clinical_df))

	# x-axis label lookup
	outcome_labels <- c(
		RP_GS_for_marked_extracted_region = "Region Gleason Pattern",
		RP_GS_for_patient_level = "Patient Gleason Score",
		RP_GG = "Region Grade Group",
		ERG_IHC = "ERG Status",
		ERG_clean = "ERG Status",
		ERG = "ERG Status",
		Race = "Self-reported race",
		AgeCat = "Age Category",
		method = "Method",
		PairedFlag = "Paired",
		Crib = "Cribriform Pattern"
	)
	x_label <- if (outcome_col %in% names(outcome_labels)) outcome_labels[[outcome_col]] else outcome_col

	# shared theme
	t14 <- theme_minimal(base_size = 14) +
		theme(
			axis.text = element_text(size = 14, face = "bold", color = "black"),
			axis.title = element_text(size = 14, face = "bold", color = "black"),
			plot.title = element_text(size = 14, face = "bold", color = "black", hjust = 0.5),
			plot.subtitle = element_text(size = 12, face = "bold", color = "black", hjust = 0.5),
			legend.text = element_text(size = 14, face = "bold", color = "black"),
			legend.title = element_text(size = 14, face = "bold", color = "black"),
			panel.background = element_rect(fill = "white"),
			panel.border = element_rect(linewidth = 1, color = "black", fill = NA),
			panel.grid.major = element_blank(),
			panel.grid.minor = element_blank(),
			axis.ticks = element_line(linewidth = 1, color = "black"),
			axis.ticks.length = unit(0.2, "cm"),
			legend.position = "none",
			axis.text.x = element_text(size = 14, face = "bold", color = "black", angle = 45, hjust = 1),
		)

	# align samples — include all matrix columns even those without clinical data
	all_sample_cols <- colnames(matrix_obj)
	clin_ids <- clinical_df[[id_col]]
	ids_with_clin <- intersect(all_sample_cols, clin_ids)
	ids_no_clin <- setdiff(all_sample_cols, clin_ids)
	ids <- c(ids_with_clin, ids_no_clin)
	if (length(ids) < 3) stop("Too few samples.")

	beta <- suppressWarnings(as.numeric(matrix_obj[pmd, ids]))
	clin_with <- if (length(ids_with_clin) > 0)
		clinical_df[match(ids_with_clin, clinical_df[[id_col]]), , drop = FALSE]
	else
		clinical_df[0, , drop = FALSE]

	if (length(ids_no_clin) > 0) {
		placeholder <- as.data.frame(
			matrix(NA, nrow = length(ids_no_clin), ncol = ncol(clinical_df)),
			stringsAsFactors = FALSE
		)
		colnames(placeholder) <- colnames(clinical_df)
		placeholder[[id_col]] <- ids_no_clin
		if (outcome_col %in% colnames(placeholder)) placeholder[[outcome_col]] <- NA_character_
		clin_no <- placeholder
	} else {
		clin_no <- clinical_df[0, , drop = FALSE]
	}
	clin_all <- rbind(clin_with, clin_no)

	df <- data.frame(
		beta = beta,
		outcome_raw = if (outcome_col %in% names(clin_all)) clin_all[[outcome_col]] else NA_character_,
		clin_all[, intersect(covars, names(clin_all)), drop = FALSE],
		check.names = FALSE, stringsAsFactors = FALSE
	)

	# recode normals
	outcome_char <- trimws(as.character(df$outcome_raw))
	outcome_char[outcome_char == ""] <- NA_character_
	oc_lc <- tolower(outcome_char)
	outcome_char[is.na(outcome_char) & ids %in% ids_no_clin] <- "Normal"
	outcome_char[!is.na(oc_lc) & oc_lc %in% c("red","normal","norm","n")] <- "Normal"

	# collapse_map: accept old->new named vector OR new->c(old) named list
	if (!is.null(collapse_map) && is.list(collapse_map) && !is.character(collapse_map)) {
		collapse_map <- unlist(lapply(names(collapse_map), function(newlab) {
			setNames(rep(newlab, length(collapse_map[[newlab]])), collapse_map[[newlab]])
		}))
	}

	if (collapse_gs == "custom") {
		stopifnot(!is.null(collapse_map))
		outcome_char <- dplyr::recode(outcome_char, !!!as.list(collapse_map), .default = outcome_char)
	} else if (collapse_gs == "gte_44") {
		outcome_char[outcome_char %in% c("4+4","4+5","5+4","5+5")] <- "4+4+"
		if (!("4+4+" %in% names(gleason_pal))) gleason_pal["4+4+"] <- gleason_pal["4+4"]
	}

	# build factor levels: Normal first, then gp_levels order, then extras
	gp_base <- if (collapse_gs == "gte_44") c("3+3","3+4","4+3","4+4+") else gp_levels
	observed <- unique(na.omit(outcome_char))
	gp_to_use <- gp_base[gp_base %in% observed]
	extra_obs <- setdiff(observed, c("Normal", gp_base))
	levels_all <- unique(c("Normal", gp_to_use, extra_obs))
	levels_all <- levels_all[levels_all %in% observed]

	df$outcome <- factor(outcome_char, levels = levels_all, ordered = TRUE)

	if (verbose) {
		message("Factor levels: ", paste(levels_all, collapse = ", "))
		print(sort(table(as.character(df$outcome)), decreasing = TRUE))
	}

	# filter complete cases
	keep <- is.finite(df$beta) & !is.na(as.character(df$outcome))
	if (length(covars)) keep <- keep & complete.cases(df[, covars, drop = FALSE])
	dfm <- df[keep, , drop = FALSE]
	dfm$outcome <- droplevels(dfm$outcome)

	if (nrow(dfm) < 3) stop("Too few usable samples after filtering.")
	if (sd(dfm$beta, na.rm = TRUE) == 0) stop("Zero variance beta.")
	if (nlevels(dfm$outcome) < 2) stop("Outcome has <2 levels after filtering.")

	# fit ordinal model
	dfm$beta_s <- as.numeric(scale(dfm$beta))
	rhs <- paste(c("beta_s", covars), collapse = " + ")
	fit <- try(
		MASS::polr(as.formula(paste("outcome ~", rhs)), data = dfm,
			Hess = TRUE, method = "logistic", control = list(maxit = maxit)),
		silent = TRUE
	)

	est <- se <- tval <- pval <- NA_real_
	if (!inherits(fit, "try-error")) {
		sm <- coef(summary(fit))
		if ("beta_s" %in% rownames(sm)) {
			est <- sm["beta_s","Value"]
			se <- sm["beta_s","Std. Error"]
			tval <- sm["beta_s","t value"]
			pval <- 2 * pnorm(abs(tval), lower.tail = FALSE)
		}
	}

	# palette
	lvls <- levels(dfm$outcome)
	pal <- setNames(rep("#E57373", length(lvls)), lvls)
	pal[intersect(names(gleason_pal), lvls)] <- gleason_pal[intersect(names(gleason_pal), lvls)]
	if ("Normal" %in% lvls && !("Normal" %in% names(gleason_pal))) pal["Normal"] <- "#BDBDBD"

	subtitle_str <- if (is.na(pval)) {
		"Ordinal model failed"
	} else if (pval < 0.001) {
		sprintf("coef=%.3f, SE=%.3f, t=%.2f, p < 0.001", est, se, tval)
	} else {
		sprintf("coef=%.3f, SE=%.3f, t=%.2f, p=%s", est, se, tval, format.pval(pval, eps = 1e-3))
	}

	# distribution plot
	p1 <- ggplot(dfm, aes(outcome, beta, fill = outcome, color = outcome)) +
		geom_violin(trim = FALSE, adjust = 1.5, alpha = 0.75, color = NA) +
		geom_boxplot(width = 0.16, outlier.shape = NA, alpha = 0.95) +
		geom_jitter(width = 0.08, alpha = 0.6, size = 1.5, show.legend = FALSE) +
		scale_fill_manual(values = pal, drop = FALSE) +
		scale_color_manual(values = pal, drop = FALSE) +
		labs(
			title = paste0("PMD: ", pmd),
			subtitle = subtitle_str,
			x = x_label,
			y = "Beta"
		) +
		coord_cartesian(ylim = c(0, 1)) +
		t14

	# significance bars
	if (isTRUE(add_sig_bars) && nlevels(dfm$outcome) >= 2) {
		lvls2 <- levels(dfm$outcome)
		comps <- switch(
			sig_mode,
			adjacent = base::Map(c, lvls2[-length(lvls2)], lvls2[-1]),
			all = utils::combn(lvls2, 2, simplify = FALSE),
			custom = sig_comparisons
		)

		test_fun <- if (sig_test == "wilcox.test") {
			function(a, b) tryCatch(stats::wilcox.test(a, b, alternative = "two.sided")$p.value,
				error = function(e) NA_real_)
		} else {
			function(a, b) tryCatch(stats::t.test(a, b)$p.value, error = function(e) NA_real_)
		}

		pv <- sapply(comps, function(cc) {
			x1 <- dfm$beta[dfm$outcome == cc[1]]
			x2 <- dfm$beta[dfm$outcome == cc[2]]
			if (length(x1) < 2 || length(x2) < 2) NA_real_ else test_fun(x1, x2)
		})
		padj <- stats::p.adjust(pv, sig_p_adjust)

		sig_df <- data.frame(
			group1 = sapply(comps, `[[`, 1),
			group2 = sapply(comps, `[[`, 2),
			p = pv,
			p.adj = padj,
			stringsAsFactors = FALSE
		)

		p_use <- if (sig_use_adjusted) sig_df$p.adj else sig_df$p
		sig_df <- sig_df[is.finite(p_use), , drop = FALSE]
		p_use <- p_use[is.finite(p_use)]

		if (sig_show_only_significant) {
			keep_sig <- p_use < sig_alpha
			sig_df <- sig_df[keep_sig, , drop = FALSE]
			p_use <- p_use[keep_sig]
		}

		if (nrow(sig_df) > 0) {
			sig_df$label <- if (sig_label == "p.signif") {
				as.character(stats::symnum(
					p_use,
					cutpoints = c(0, 1e-4, 1e-3, 1e-2, 0.05, 1),
					symbols = c("****","***","**","*","ns")
				))
			} else if (sig_label == "p.format") {
				format.pval(p_use, eps = 1e-3)
			} else {
				paste0(if (sig_use_adjusted) "adj p=" else "p=", format.pval(p_use, eps = 1e-3))
			}

			rng <- diff(range(dfm$beta, na.rm = TRUE))
			if (rng == 0) rng <- 1
			sig_df$y.position <- sapply(seq_len(nrow(sig_df)), function(i) 1.02 + (i - 1) * 0.07)

			p1 <- p1 + ggpubr::stat_pvalue_manual(
				sig_df,
				xmin = "group1",
				xmax = "group2",
				label = "label",
				y.position = "y.position",
				tip.length = 0.01
			)
		}
	}

	# probability curve plot
	p2 <- NULL
	if (isTRUE(add_prob_plot) && !inherits(fit, "try-error")) {
		grid <- data.frame(beta = seq(min(dfm$beta), max(dfm$beta), length.out = 200))
		nd <- transform(grid, beta_s = (beta - mean(dfm$beta)) / sd(dfm$beta))
		for (v in covars) {
			nd[[v]] <- if (is.numeric(dfm[[v]])) median(dfm[[v]], na.rm = TRUE) else
				factor(levels(dfm[[v]])[1], levels = levels(dfm[[v]]))
		}
		pr <- as.data.frame(predict(fit, newdata = nd, type = "probs"))
		pr$beta <- grid$beta
		pr_long <- tidyr::pivot_longer(pr, -beta, names_to = "Level", values_to = "Prob")

		pal2 <- setNames(rep("#E57373", length(unique(pr_long$Level))), unique(pr_long$Level))
		pal2[intersect(names(gleason_pal), names(pal2))] <- gleason_pal[intersect(names(gleason_pal), names(pal2))]
		if ("Normal" %in% names(pal2) && !("Normal" %in% names(gleason_pal))) pal2["Normal"] <- "#BDBDBD"

		p2 <- ggplot(pr_long, aes(beta, Prob, color = Level)) +
			geom_line(linewidth = 1) +
			scale_color_manual(values = pal2, drop = FALSE) +
			labs(
				title = paste0("Predicted probabilities — ", pmd),
				x = "Beta",
				y = paste0("P(", x_label, ")")
			) +
			t14 +
			theme(legend.position = "right") +
			coord_cartesian(ylim = c(0, 1))
	}

	# stats table
	stats_df <- data.frame(
		PMD = pmd,
		n = nrow(dfm),
		coef = est,
		se = se,
		t = tval,
		p = pval,
		outcome_col = outcome_col,
		covariates = paste(covars, collapse = ","),
		stringsAsFactors = FALSE
	)

	stub <- if (is.null(out_prefix)) paste0("pmd_", pmd, "_", outcome_col) else out_prefix

	utils::write.table(stats_df, paste0(stub, "_stats.tsv"),
		sep = "\t", quote = FALSE, row.names = FALSE)
	ggplot2::ggsave(paste0(stub, "_dist.pdf"), p1, width = width, height = height)
	ggplot2::ggsave(paste0(stub, "_dist.png"), p1, width = width, height = height, dpi = dpi)

	if (!is.null(p2)) {
		ggplot2::ggsave(paste0(stub, "_prob.pdf"), p2, width = width, height = height)
		ggplot2::ggsave(paste0(stub, "_prob.png"), p2, width = width, height = height, dpi = dpi)
	}

	invisible(list(
		stats = stats_df,
		dist_plot = p1,
		prob_plot = p2,
		fit = if (inherits(fit, "try-error")) NULL else fit
	))
}
