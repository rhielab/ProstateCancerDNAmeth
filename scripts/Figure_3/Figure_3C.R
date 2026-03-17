library(ggplot2)
library(dplyr)
library(stringr)
library(scales)
library(cowplot)
library(readxl)

EXCEL_FILE <- "../pathway_analysis_hypo_hyper.xlsx"
TOP_N_HYPO <- 10
TOP_N_HYPER <- 10
FDR_CUTOFF <- 0.05
OUTPUT_DIR <- "GSEA_OUTPUT"

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

lighten <- function(col, factor = 0.4) {
	v <- col2rgb(col) / 255
	v <- v + (1 - v) * factor
	rgb(v[1], v[2], v[3])
}

clean_name <- function(x) {
	x |>
		str_remove("^GOBP_") |>
		str_replace_all("_", " ") |>
		str_to_title() |>
		str_wrap(width = 45)
}

read_gobp <- function(file, sheet, top_n = NULL, p_cutoff = 0.05) {
	df <- read_excel(file, sheet = sheet) |>
		rename(pathway_id = 1, num_genes = 4, num_overlap = 5, p_value = 6) |>
		filter(str_starts(pathway_id, "GOBP"), p_value < p_cutoff) |>
		mutate(
			neg_log10_p = -log10(p_value),
			gene_ratio = num_overlap / num_genes,
			term_label = clean_name(pathway_id)
		) |>
		arrange(p_value)
	if (!is.null(top_n)) df <- slice_head(df, n = top_n)
	df
}

hyper_df <- read_gobp(EXCEL_FILE, "HYPER - GSEA", top_n = TOP_N_HYPER, p_cutoff = FDR_CUTOFF)

base_theme <- theme_classic(base_size = 11) +
	theme(
		axis.text.y = element_text(size = 11, colour = "black", lineheight = 1.2, face = "bold"),
		axis.text.x = element_text(size = 11, colour = "black", face = "bold"),
		axis.title.x = element_text(size = 10, colour = "black", margin = margin(t = 6)),
		axis.title.y = element_blank(),
		plot.title = element_text(size = 12, face = "bold", hjust = 0, margin = margin(b = 6)),
		plot.subtitle = element_text(size = 9, colour = "black", hjust = 0),
		legend.title = element_text(size = 9, face = "bold"),
		legend.text = element_text(size = 8),
		legend.key.size = unit(0.4, "cm"),
		panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.4),
		panel.grid.minor = element_blank(),
		plot.margin = margin(10, 15, 10, 10)
	)

make_dot_plot <- function(df, title, subtitle, dot_colour) {
	df <- mutate(df, term_label = factor(term_label, levels = rev(term_label)))
	ggplot(df, aes(x = neg_log10_p, y = term_label)) +
		geom_segment(aes(x = 0, xend = neg_log10_p, yend = term_label),
			colour = "grey75", linewidth = 0.5) +
		geom_point(aes(size = gene_ratio, fill = neg_log10_p),
			shape = 21, colour = "white", stroke = 0.3) +
		scale_fill_gradient(
			low = lighten(dot_colour, 0.5),
			high = dot_colour,
			name = expression(-log[10](italic(p)))
		) +
		scale_size_continuous(
			name = "Gene ratio",
			range = c(3, 9),
			labels = label_number(accuracy = 0.001)
		) +
		scale_x_continuous(
			expand = expansion(mult = c(0, 0.08)),
			labels = label_number(accuracy = 1)
		) +
		geom_vline(xintercept = -log10(FDR_CUTOFF),
			linetype = "dashed", colour = "grey50", linewidth = 0.4) +
		labs(
			title = title,
			subtitle = subtitle,
			x = expression(-log[10](italic(p)*"-value"))
		) +
		base_theme +
		guides(
			fill = guide_colourbar(barwidth = 0.8, barheight = 4, order = 1),
			size = guide_legend(order = 2, override.aes = list(fill = dot_colour))
		)
}

p_hyper <- make_dot_plot(
	df = hyper_df,
	title = "Hypermethylation — GOBP Enrichment",
	subtitle = sprintf("Top %d GOBP terms (p < %.2f)", nrow(hyper_df), FDR_CUTOFF),
	dot_colour = "#D7191C"
)

hyper_h <- max(4, nrow(hyper_df) * 0.38 + 1.5)

ggsave(file.path(OUTPUT_DIR, "GOBP_hyper_gsea.pdf"), p_hyper, width = 6.5, height = hyper_h + 0.5)

