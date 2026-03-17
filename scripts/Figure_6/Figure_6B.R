library(data.table)
library(GenomicRanges)
library(GenomeInfoDb)
library(regioneR)
library(ggplot2)
library(ggridges)

EARLY_BED <- "early.PMD.sorted.clean.bed"
STEPWISE_BED <- "stepwise.PMD.sorted.clean.bed"
LATE_BED <- "late.PMD.sorted.clean.bed"
ALL_BED <- "top.PMD.progression.bed"
OUT_DIR <- "Figure_6B"
N_SAMP <- 5000
set.seed(42)

load_bed_gr <- function(path) {
	dt <- fread(path, header = FALSE, select = 1:3,
		col.names = c("chr", "start", "end"))
	dt[, start := as.integer(start) + 1L]  # 0-based -> 1-based
	gr <- GRanges(seqnames = dt$chr, ranges = IRanges(dt$start, dt$end))
	seqlevelsStyle(gr) <- "UCSC"
	keepStandardChromosomes(gr, pruning.mode = "coarse")
}

early_gr <- load_bed_gr(EARLY_BED)
stepwise_gr <- load_bed_gr(STEPWISE_BED)
late_gr <- load_bed_gr(LATE_BED)
all_gr <- load_bed_gr(ALL_BED)

cyto_dt <- fread(
	"https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz",
	header = FALSE, col.names = c("chr", "start0", "end", "band", "gieStain")
)
cyto <- GRanges(
	seqnames = cyto_dt$chr,
	ranges   = IRanges(start = cyto_dt$start0 + 1L, end = cyto_dt$end),
	band     = cyto_dt$band,
	gieStain = cyto_dt$gieStain
)
seqlevelsStyle(cyto) <- "UCSC"
cyto <- keepStandardChromosomes(cyto, pruning.mode = "coarse")

null_gr <- randomizeRegions(all_gr, genome = "hg38", allow.overlaps = TRUE)
seqlevelsStyle(null_gr) <- "UCSC"
null_gr <- keepStandardChromosomes(null_gr, pruning.mode = "coarse")

## generating a proximity score
get_proximity_vectors <- function(gr, cyto,
	chromosomes = paste0("chr", 1:22),
	weight = c("bp", "count")) {

	weight <- match.arg(weight)
	out <- lapply(chromosomes, function(chr) {
		g <- gr[seqnames(gr) == chr]
		if (!length(g)) return(NULL)
		acen <- cyto[seqnames(cyto) == chr & mcols(cyto)$gieStain == "acen"]
		if (length(acen) < 2) return(NULL)
		cen_start <- min(start(acen))
		cen_end   <- max(end(acen))
		chr_cyto  <- cyto[seqnames(cyto) == chr]
		chr_start <- min(start(chr_cyto))
		chr_end   <- max(end(chr_cyto))
		mid <- start(g) + (width(g) - 1) / 2
		w   <- if (weight == "bp") width(g) else rep(1, length(g))
		d_c <- ifelse(mid < cen_start, cen_start - mid,
			ifelse(mid > cen_end, mid - cen_end, 0))
		d_t <- pmin(mid - chr_start, chr_end - mid)
		p   <- d_c / (d_c + d_t + 1e-9)
		data.table(p = p, w = w)
	})
	rbindlist(out)
}

early_pw <- get_proximity_vectors(early_gr, cyto, weight = "bp")
stepwise_pw <- get_proximity_vectors(stepwise_gr, cyto, weight = "bp")
late_pw <- get_proximity_vectors(late_gr, cyto, weight = "bp")
all_pw <- get_proximity_vectors(all_gr, cyto, weight = "bp")
null_pw <- get_proximity_vectors(null_gr, cyto, weight = "bp")

wsamp <- function(pw, n = N_SAMP) {
	sample(pw$p, n, replace = TRUE, prob = pw$w / sum(pw$w))
}

ridge_df <- rbindlist(list(
	data.table(p = wsamp(early_pw), group = "Early"),
	data.table(p = wsamp(stepwise_pw), group = "Stepwise"),
	data.table(p = wsamp(late_pw), group = "Late"),
	data.table(p = wsamp(all_pw),group = "Severity"),
	data.table(p = wsamp(null_pw), group = "Null")
))
ridge_df[, group := factor(group, levels = c("Null", "Severity", "Early", "Late", "Stepwise"))]

null_median <- median(ridge_df$p[ridge_df$group == "Null"])

p6b <- ggplot(ridge_df, aes(x = p, y = group, fill = group, color = group)) +
	geom_density_ridges(
		alpha = 0.7,
		scale  = 0.95,
		bandwidth = 0.08,
		quantile_lines = TRUE,
		quantiles = 2
	) +
	geom_vline(xintercept = null_median, linetype = "dashed",
		color = "black", linewidth = 0.7) +
	scale_fill_manual(values = c(
		"Null" = "#D3D3D3",
		"Early" = "#4DB6AC",
		"Stepwise" = "#FFD54F",
		"Late"= "#828282",
		"Severity" = "#6D4C41"
	)) +
	scale_color_manual(values = c(
		"Null" = "#D3D3D3",
		"Early" = "#4DB6AC",
		"Stepwise" = "#FFD54F",
		"Late" = "#828282",
		"Severity" = "#6D4C41"
	)) +
	scale_x_continuous(
		limits = c(0, 1),
		breaks = c(0, 0.5, 1),
		labels = c("Centromere-\nproximal", "0.5", "Telomere-\nproximal")
	) +
	labs(title = "PMD proximity to centromere vs telomere", x = NULL, y = NULL) +
	theme(
		panel.grid = element_blank(),
		panel.background  = element_blank(),
		panel.border = element_blank(),
		axis.line.x= element_line(color = "black"),
		axis.text = element_text(size = 14, face = "bold", color = "black"),
		axis.title = element_text(size = 14, face = "bold", color = "black"),
		plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
		legend.text = element_text(size = 12, face = "bold"),
		axis.ticks= element_line(color = "black"),
		axis.ticks.length = unit(0.2, "cm"),
		legend.position = "none"
	)

ggsave(file.path(OUT_DIR, "figure_6B.pdf"), p6b, width = 6, height = 5)
