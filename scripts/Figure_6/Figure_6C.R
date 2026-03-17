library(data.table)
library(ggplot2)
library(ggpubr)

EARLY_BED <- "early.PMD.sorted.clean.bed"
STEPWISE_BED <- "stepwise.PMD.sorted.clean.bed"
LATE_BED <- "late.PMD.sorted.clean.bed"
ALL_BED <- "top.PMD.progression.bed"
OUT_DIR <- "Figure_6C"

load_bed <- function(path, group_name) {
	dt <- fread(path, header = FALSE, select = 1:3,
		col.names = c("chr", "start", "end"))
	dt[, width_bp := as.numeric(end - start)]
	dt[, group := group_name]
	dt[width_bp > 0]
}

df_sizes <- rbindlist(list(
	load_bed(EARLY_BED, "early"),
	load_bed(STEPWISE_BED, "stepwise"),
	load_bed(LATE_BED, "late"),
	load_bed(ALL_BED, "progression")
))
df_sizes[, log10_width := log10(width_bp)]
df_sizes[, group := factor(group, levels = c("progression", "early", "late", "stepwise"))]

t14 <- theme_minimal(base_size = 14) +
	theme(
		legend.position = "none",
		axis.text = element_text(size = 14, face = "bold", color = "black"),
		axis.title = element_text(size = 14, face = "bold", color = "black"),
		plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
		panel.grid = element_blank(),
		panel.border = element_rect(linewidth = 1, color = "black", fill = NA),
		axis.ticks = element_line(color = "black"),
		axis.ticks.length = unit(0.2, "cm")
	)

p6c <- ggplot(df_sizes, aes(x = group, y = log10_width, fill = group)) +
	geom_violin(trim = TRUE, alpha = 0.6, color = NA) +
	geom_boxplot(width = 0.1, outlier.shape = NA, alpha = 0.9) +
	geom_jitter(width = 0.12, size = 0.5, alpha = 0.45) +
	scale_fill_manual(values = c(
		progression = "#6D4C41",
		early = "#4DB6AC",
		late = "#828282",
		stepwise = "#FFD54F"
	)) +
	stat_compare_means(
		comparisons = list(
			c("early", "late"),
			c("stepwise", "late"),
			c("late", "progression")
		),
		method = "wilcox.test",
		label = "p.signif"
	) +
	labs(
		title = "PMD width distributions by class",
		y = expression(log[10]~"(PMD length)"),
		x = NULL
	) +
	t14

ggsave(file.path(OUT_DIR, "figure_6C.pdf"), p6c, width = 6, height = 5)
ggsave(file.path(OUT_DIR, "figure_6C.png"), p6c, width = 6, height = 5, dpi = 300)
cat("Wrote figure_6C.pdf/.png\n")
