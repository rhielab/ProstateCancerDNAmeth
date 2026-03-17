library(readr)
library(ggplot2)
library(ggrepel)

INPUT_FILE <- "homer_results_allhypo_H3K27acknownResults.txt"
OUT_DIR <- "MOTIF_ANALYSIS"
TOP_N <- 15

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

df <- read_tsv(INPUT_FILE, col_types = cols(.default = "c"))

df$neg_log10_p <- -as.numeric(df[["Log P-value"]])
df$pct_target <- as.numeric(gsub("%", "", df[["% of Target Sequences with Motif"]]))
df$pct_bg <- as.numeric(gsub("%", "", df[["% of Background Sequences with Motif"]]))
df$motif_short <- trimws(gsub("\\..*$", "", gsub("_HUMAN.*", "", df[["Motif Name"]])))

df <- df[order(-df$neg_log10_p, na.last = TRUE), , drop = FALSE]
top_df <- df[seq_len(min(TOP_N, nrow(df))), , drop = FALSE]

assign_family <- function(motif) {
	m <- toupper(motif)
	if (grepl("^FOS|^JUN|AP-1|^ATF|BATF|FOSL", m)) return("AP-1 / bZIP")
	if (grepl("^SOX", m)) return("SOX")
	if (grepl("^FOXA|^FOXP|^FOXO|^FOX", m)) return("FOX")
	if (grepl("^STAT", m)) return("STAT")
	if (grepl("^PRDM", m)) return("PRDM")
	if (grepl("^TWIST|TWST", m)) return("TWIST / bHLH")
	if (grepl("^NFKB|^RELA|^RELB", m)) return("NF-kB")
	if (grepl("^TCF|^LEF|TCF7", m)) return("TCF/LEF")
	if (grepl("^ETS|^ERG|^ELF|^ETV|^EWS", m)) return("ETS family")
	return("Other")
}
top_df$family <- vapply(top_df$motif_short, assign_family, character(1))

pal <- c(
	"FOX" = "#59A14F",
	"ETS family" = "#EDC948",
	"Other" = "#7F7F7F"
)
missing <- setdiff(unique(top_df$family), names(pal))
if (length(missing)) {
	extra <- setNames(grDevices::rainbow(length(missing)), missing)
	pal <- c(pal, extra)
}

top_df$motif_short <- factor(top_df$motif_short, levels = rev(top_df$motif_short))

t14 <- theme_minimal(base_size = 14) +
	theme(
		axis.text = element_text(size = 14, face = "bold", color = "black"),
		axis.title = element_text(size = 14, face = "bold", color = "black"),
		plot.title = element_text(size = 14, face = "bold", color = "black", hjust = 0.5),
		panel.background = element_rect(fill = "white"),
		panel.border = element_rect(linewidth = 1, color = "black", fill = NA),
		panel.grid.major = element_blank(),
		panel.grid.minor = element_blank(),
		axis.ticks = element_line(linewidth = 1, color = "black"),
		axis.ticks.length = unit(0.2, "cm"),
		legend.position = "right"
	)

p <- ggplot(top_df, aes(x = motif_short, y = neg_log10_p, fill = family)) +
	geom_col(width = 0.7, color = "black", linewidth = 0.25) +
	coord_flip() +
	scale_fill_manual(values = pal, name = "TF family") +
	scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
	geom_text(aes(label = sprintf("%.1f%%", pct_target)),
		hjust = -0.05, size = 3, color = "black", fontface = "bold") +
	labs(
		x = NULL,
		y = bquote(-log[10](p)),
		title = paste0("Top ", nrow(top_df), " enriched motifs — hypomethylated regions")
	) +
	t14

ggsave(file.path(OUT_DIR, "figure_4D_motif_bar.pdf"), p, width = 6, height = 7)
