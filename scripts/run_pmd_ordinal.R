## run_pmd_ordinal.R
## Runs ordinal (or binary logistic) regression of PMD/DMR methylation on a
## clinical outcome across all rows of a numeric matrix.

run_pmd_ordinal <- function(
	mat,
	clinical_df,
	coords_df = NULL,
	id_col = "ARRAY_SAMPLES",
	outcome_col = "RP_GS_for_marked_extracted_region",
	gp_levels = c("3+3", "3+4", "4+3", "4+4", "4+5", "5+4", "5+5"),
	padjust_method = "BH",
	p_filter = NULL,
	top_n = NULL,
	collapse_gs = c("none", "gte_44", "custom"),
	collapse_map = NULL,
	min_n = 10,
	maxit = 200,
	feature_prefix = "PMD_",
	coords_id_col = "PMD"
) {
library(MASS)
library(dplyr)
	collapse_gs <- match.arg(collapse_gs)

	# coerce to numeric matrix
	if (!is.matrix(mat)) {
		if (!is.numeric(mat[[1]]) && !is.integer(mat[[1]])) {
			rn <- mat[[1]]
			mat <- as.data.frame(mat[, -1, drop = FALSE])
			rownames(mat) <- rn
		}
		mat[] <- lapply(mat, function(z) {
			if (is.character(z)) z[z %in% c(".", "", "NA")] <- NA
			suppressWarnings(as.numeric(z))
		})
		mat <- as.matrix(mat)
		storage.mode(mat) <- "numeric"
	}
	if (is.null(rownames(mat))) rownames(mat) <- paste0(feature_prefix, seq_len(nrow(mat)))

	# align samples
	common_ids <- intersect(colnames(mat), clinical_df[[id_col]])
	mat_aln <- mat[, common_ids, drop = FALSE]
	clin <- clinical_df %>%
		filter(.data[[id_col]] %in% common_ids) %>%
		arrange(match(.data[[id_col]], common_ids))

	# build outcome with optional collapsing
	out_chr <- as.character(clin[[outcome_col]])
	if (any(out_chr %in% gp_levels, na.rm = TRUE))
		out_chr <- as.character(factor(out_chr, levels = gp_levels, ordered = TRUE))

	out_fac <- switch(
		collapse_gs,

		gte_44 = {
			out_chr[out_chr %in% c("4+4", "4+5", "5+4", "5+5")] <- "4+4+"
			new_lvls <- c("3+3", "3+4", "4+3", "4+4+")
			factor(out_chr, levels = intersect(new_lvls, unique(out_chr)), ordered = TRUE)
		},

		custom = {
			out_collapsed <- dplyr::recode(out_chr, !!!as.list(collapse_map), .default = out_chr)
			rank_map <- setNames(seq_along(gp_levels), gp_levels)
			ranks <- rank_map[out_chr]
			if (all(is.na(ranks))) {
				factor(out_collapsed, levels = sort(unique(out_collapsed)), ordered = FALSE)
			} else {
				grp_rank <- tapply(ranks, out_collapsed, function(x) min(x, na.rm = TRUE))
				factor(out_collapsed, levels = names(sort(grp_rank)), ordered = TRUE)
			}
		},

		none = factor(out_chr, levels = intersect(gp_levels, unique(out_chr)), ordered = TRUE)
	)
	out_fac <- droplevels(out_fac)

	# per-row fit
	fit_one <- function(y) {
		y <- suppressWarnings(as.numeric(y))
		ok <- is.finite(y) & !is.na(out_fac)
		if (sum(ok) < min_n) return(c(estimate = NA, se = NA, t = NA, p = NA, reason = "few_nonmiss"))
		yy <- y[ok]
		oo <- droplevels(out_fac[ok])
		if (sd(yy) == 0) return(c(estimate = NA, se = NA, t = NA, p = NA, reason = "zero_sd"))
		if (nlevels(oo) < 2) return(c(estimate = NA, se = NA, t = NA, p = NA, reason = "one_level"))
		ys <- suppressWarnings(as.numeric(scale(yy)))
		if (!all(is.finite(ys))) return(c(estimate = NA, se = NA, t = NA, p = NA, reason = "scale_nonfinite"))
		dat <- data.frame(x = ys, y = oo)

		if (nlevels(oo) == 2) {
			fit <- try(glm(y ~ x, data = dat, family = binomial("logit")), silent = TRUE)
			if (inherits(fit, "try-error")) return(c(estimate = NA, se = NA, t = NA, p = NA, reason = "glm_error"))
			sm <- try(summary(fit)$coefficients, silent = TRUE)
			if (inherits(sm, "try-error") || !"x" %in% rownames(sm))
				return(c(estimate = NA, se = NA, t = NA, p = NA, reason = "glm_coef_fail"))
			est <- sm["x", "Estimate"]; se <- sm["x", "Std. Error"]
			z <- sm["x", "z value"]; p <- sm["x", "Pr(>|z|)"]
			if (!all(is.finite(c(est, se, z, p)))) return(c(estimate = NA, se = NA, t = NA, p = NA, reason = "glm_nonfinite"))
			return(c(estimate = est, se = se, t = z, p = p, reason = "ok"))
		}

		fit <- try(MASS::polr(y ~ x, data = dat, Hess = TRUE, method = "logistic",
			control = list(maxit = maxit)), silent = TRUE)
		if (inherits(fit, "try-error")) return(c(estimate = NA, se = NA, t = NA, p = NA, reason = "polr_error"))
		if (is.null(fit$Hessian) || any(!is.finite(fit$Hessian)))
			return(c(estimate = NA, se = NA, t = NA, p = NA, reason = "bad_hessian"))
		sm <- try(coef(summary(fit)), silent = TRUE)
		if (inherits(sm, "try-error") || !"x" %in% rownames(sm))
			return(c(estimate = NA, se = NA, t = NA, p = NA, reason = "polr_coef_fail"))
		est <- sm["x", "Value"]; se <- sm["x", "Std. Error"]; t <- sm["x", "t value"]
		if (!all(is.finite(c(est, se, t)))) return(c(estimate = NA, se = NA, t = NA, p = NA, reason = "polr_nonfinite"))
		p <- 2 * pnorm(abs(t), lower.tail = FALSE)
		c(estimate = est, se = se, t = t, p = p, reason = "ok")
	}

	res <- as.data.frame(t(apply(mat_aln, 1, fit_one)), stringsAsFactors = FALSE)
	for (nm in c("estimate", "se", "t", "p")) res[[nm]] <- suppressWarnings(as.numeric(res[[nm]]))
	res$feature <- rownames(mat_aln)
	res$q_BH <- p.adjust(res$p, method = padjust_method)
	res <- res %>% relocate(feature) %>% arrange(p)

	if (!is.null(p_filter)) res <- filter(res, is.finite(p) & p < p_filter)
	if (!is.null(top_n)) res <- slice_head(res, n = min(top_n, nrow(res)))

	# optional BED output
	res_bed <- NULL
	if (!is.null(coords_df)) {
		coords_use <- as.data.frame(coords_df, stringsAsFactors = FALSE)
		needed <- c("chr", "start", "end", coords_id_col)
		coords_use <- coords_use[match(res$feature, coords_use[[coords_id_col]]), , drop = FALSE]
		res_bed <- cbind(coords_use[, needed, drop = FALSE], res)
		res_bed$q_BH <- p.adjust(res_bed$p, method = padjust_method)
		res_bed <- arrange(res_bed, p)
	}

	list(
		res = res,
		res_bed = res_bed,
		aligned_matrix = mat_aln,
		clinical = clin,
		outcome = out_fac
	)
}
