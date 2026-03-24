library(data.table)
library(GenomicRanges)
library(IRanges)
library(regioneR)
library(ggplot2)
library(scales)

PMD_FILE <- "shared.PMD.chr12.clean.bed"
OUT_DIR <- "Figure_5HI"
BIN_SIZE <- 1000000L
N_PERM <- 1000L
SEED <- 42L

set.seed(SEED)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# load PMDs
pmd_dt <- fread(PMD_FILE, header = FALSE, sep = "\t", showProgress = FALSE,
	select = 1:3, col.names = c("chr", "start", "end"))
pmd_dt[, start := as.integer(start)]
pmd_dt[, end := as.integer(end)]
pmd_dt <- pmd_dt[!is.na(chr) & end > start]
cat(sprintf("Loaded %d PMDs\n", nrow(pmd_dt)))

pmd_gr <- GRanges(
	seqnames = pmd_dt$chr,
	ranges = IRanges(start = pmd_dt$start + 1L, end = pmd_dt$end)
)

# chromosome sizes from PMD coords
genome_dt <- pmd_dt[, .(size = max(end)), by = chr][size >= 1e5]
genome_gr <- GRanges(
	seqnames = genome_dt$chr,
	ranges = IRanges(start = 1L, end = genome_dt$size)
)

# tile genome
tiles <- lapply(seq_len(nrow(genome_dt)), function(i) {
	ch <- genome_dt$chr[i]
	len <- genome_dt$size[i]
	st <- seq(1L, len, by = BIN_SIZE)
	en <- pmin(st + BIN_SIZE - 1L, len)
	GRanges(seqnames = ch, ranges = IRanges(start = st, end = en))
})
bins_gr <- do.call(c, tiles)

# observed counts + clustering stat
obs_counts <- as.integer(countOverlaps(bins_gr, pmd_gr))

clustering_stat <- function(pmd, bins, ...) {
	cts <- as.integer(countOverlaps(bins, pmd))
	n_ge1 <- sum(cts >= 1L)
	if (n_ge1 == 0L) return(NA_real_)
	sum(cts >= 2L) / n_ge1
}

obs_stat <- clustering_stat(pmd_gr, bins_gr)
bins_with_1p <- sum(obs_counts >= 1L)
bins_with_2p <- sum(obs_counts >= 2L)
ci <- binom.test(bins_with_2p, bins_with_1p)$conf.int

# Poisson null
lambda <- mean(obs_counts)
p_ge2_uncond <- 1 - dpois(0, lambda) - dpois(1, lambda)
p_ge1_uncond <- 1 - dpois(0, lambda)
poisson_cond <- p_ge2_uncond / p_ge1_uncond
prop_pval <- prop.test(bins_with_2p, bins_with_1p, p = poisson_cond,
	alternative = "greater", correct = FALSE)$p.value

cat(sprintf("Obs P(>=2|>=1) = %.4f  Poisson expected = %.4f  prop.test p = %.4g\n",
	obs_stat, poisson_cond, prop_pval))

# regioneR permutation test
perm_result <- permTest(
	A = pmd_gr,
	ntimes = N_PERM,
	randomize.function = randomizeRegions,
	evaluate.function = clustering_stat,
	bins = bins_gr,
	genome = genome_gr,
	alternative = "greater",
	verbose = FALSE
)
null_vals <- perm_result[[1]]$permuted
emp_pval <- perm_result[[1]]$pval
cat(sprintf("Empirical p (regioneR, n=%d) = %.4g\n", N_PERM, emp_pval))

# save outputs
fwrite(data.table(
	chr = as.character(seqnames(bins_gr)),
	start = start(bins_gr) - 1L,
	end = end(bins_gr),
	n_PMD = obs_counts
), file.path(OUT_DIR, "bins_counts_1Mb.tsv"), sep = "\t")

fwrite(data.table(
	obs_stat = obs_stat,
	ci_low = ci[1],
	ci_high = ci[2],
	lambda = lambda,
	poisson_cond = poisson_cond,
	prop_test_pval = prop_pval,
	empirical_pval = emp_pval
), file.path(OUT_DIR, "summary_1Mb.tsv"), sep = "\t")

fwrite(data.table(null = null_vals),
	file.path(OUT_DIR, "permutation_null_1Mb.tsv"), sep = "\t")

# Figure 5I — bin count distribution
dist_dt <- data.table(
	cat = factor(fifelse(obs_counts == 0L, "0", fifelse(obs_counts == 1L, "1", "2+")),
		levels = c("0", "1", "2+"))
)[, .(N = .N), by = cat][, prop := N / sum(N)]

p_5I <- ggplot(dist_dt, aes(x = cat, y = prop, fill = cat)) +
	geom_col(color = "black", width = 0.6) +
	scale_fill_manual(values = c("0" = "#D0D6DC", "1" = "#4C78A8", "2+" = "#F58518")) +
	scale_y_continuous(labels = percent_format(accuracy = 1),
		limits = c(0, max(dist_dt$prop) * 1.1)) +
	labs(x = "PMDs per 1 Mb bin", y = "Proportion of bins") +
	theme_classic(base_size = 14) +
	theme(legend.position = "none")

# Figure 5J — permutation null
p_5J <- ggplot(data.frame(null = null_vals), aes(x = null)) +
	geom_histogram(binwidth = 0.01, fill = "grey80", color = "grey40") +
	geom_vline(xintercept = obs_stat, color = "#4C78A8", linewidth = 1.2) +
	geom_vline(xintercept = poisson_cond, color = "#D55E00", linetype = "dashed", linewidth = 1) +
	annotate("text", x = obs_stat, y = Inf, vjust = 2, hjust = 1.1,
		label = sprintf("obs = %.3f", obs_stat), color = "#4C78A8", size = 4) +
	annotate("text", x = poisson_cond, y = Inf, vjust = 2, hjust = -0.1,
		label = sprintf("Poisson = %.3f", poisson_cond), color = "#D55E00", size = 4) +
	labs(
		x = "P(\u22652 | \u22651) under permutation null",
		y = "Count",
		title = "PMDs cluster at the megabase scale",
		subtitle = sprintf("regioneR permutation (n = %d)  |  p = %.3g", N_PERM, emp_pval)
	) +
	theme_minimal(base_size = 13)

ggsave(file.path(OUT_DIR, "figure_5I_bin_distribution.pdf"), p_5H, width = 5, height = 4)
ggsave(file.path(OUT_DIR, "figure_5I_bin_distribution.png"), p_5H, width = 5, height = 4, dpi = 300)
ggsave(file.path(OUT_DIR, "figure_5J_permutation_null.pdf"), p_5I, width = 5.5, height = 4.5)
ggsave(file.path(OUT_DIR, "figure_5J_permutation_null.png"), p_5I, width = 5.5, height = 4.5, dpi = 300)

cat("Done.\n")
