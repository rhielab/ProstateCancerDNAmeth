library(data.table)
library(ggplot2)

PMD_BED <- "shared.PMD.chr12.clean.bed"
GENE_BIOTYPE_GTF <- "../gencode.v44.annotation.gtf"
OUT_DIR <- "PMD_size_gene_density"
OUT_STUB <- "PMD_size_gene_density"

pmds <- fread(PMD_BED, header = FALSE, col.names = c("chr", "start", "end"))
pmds[, PMD := paste0("PMD_", .I)]
pmds[, pmd_len := end - start]
pmds <- pmds[pmd_len > 0]
setkey(pmds, chr, start, end)

gtf_raw <- fread(
	cmd = paste("grep -v '^#'", shQuote(GENE_BIOTYPE_GTF)),
	sep = "\t", header = FALSE, select = c(1, 3, 4, 5, 9),
	col.names = c("chr", "feature", "start", "end", "attributes")
)

genes <- gtf_raw[feature == "gene"]
genes[, ensembl_base := sub("\\..*", "", sub('.*gene_id "([^"]+)".*', "\\1", attributes))]
genes[, gene_type := sub('.*gene_type "([^"]+)".*', "\\1", attributes)]
genes <- genes[!grepl("pseudogene", gene_type, ignore.case = TRUE)]
genes <- genes[, .(chr, start, end, ensembl_base)]
setkey(genes, chr, start, end)

hits <- foverlaps(genes, pmds, type = "any", nomatch = NULL)

pmd_summary <- hits[, .(
	pmd_len = pmd_len[1],
	n_genes = uniqueN(ensembl_base)
), by = PMD]

zero_pmds <- pmds[!PMD %in% pmd_summary$PMD, .(PMD, pmd_len, n_genes = 0L)]
pmd_summary <- rbind(pmd_summary, zero_pmds)

pmd_summary[, gene_density := n_genes / (pmd_len / 1e4)]
pmd_summary[, log10_len := log10(pmd_len)]

qs <- quantile(pmd_summary$gene_density[pmd_summary$n_genes > 0],
	probs = c(0.25, 0.75), na.rm = TRUE)

pmd_summary[, gene_class := fifelse(
	n_genes == 0, "no_genes",
	fifelse(gene_density <= qs[1], "gene_poor",
		fifelse(gene_density >= qs[2], "gene_rich", "intermediate"))
)]
pmd_summary[, gene_class := factor(gene_class,
	levels = c("no_genes", "gene_poor", "intermediate", "gene_rich"))]

cat(sprintf("Gene density quartiles (genes/10kb): Q1=%.3f  Q3=%.3f\n", qs[1], qs[2]))
cat(sprintf("PMDs — no_genes: %d  gene_poor: %d  intermediate: %d  gene_rich: %d  (total: %d)\n",
	sum(pmd_summary$gene_class == "no_genes"),
	sum(pmd_summary$gene_class == "gene_poor"),
	sum(pmd_summary$gene_class == "intermediate"),
	sum(pmd_summary$gene_class == "gene_rich"),
	nrow(pmd_summary)))

prism_theme <- theme_classic(base_size = 14) +
	theme(
		legend.position = "none",
		axis.text = element_text(color = "black"),
		axis.title = element_text(color = "black"),
		axis.line = element_line(linewidth = 0.8),
		axis.ticks = element_line(linewidth = 0.8),
		plot.title = element_text(face = "bold", hjust = 0.5),
		plot.subtitle = element_text(hjust = 0.5)
	)

fill_vals <- c(
	"no_genes" = "#B0BEC5",
	"gene_poor" = "#E57373",
	"gene_rich" = "#4DB6AC"
)

p2 <- ggplot(
	pmd_summary[gene_class %in% c("no_genes", "gene_poor", "gene_rich")],
	aes(x = gene_class, y = log10_len, fill = gene_class)
) +
	geom_boxplot(width = 0.5, outlier.shape = NA, color = "black",
		linewidth = 0.8, alpha = 0.9) +
	geom_jitter(width = 0.12, size = 1.6, alpha = 0.7, color = "black") +
	scale_fill_manual(values = fill_vals) +
	prism_theme +
	labs(
		title = "PMD size by gene density class",
		subtitle = "Gene-poor = bottom quartile  |  Gene-rich = top quartile (genes/Mb)",
		x = NULL,
		y = expression(log[10]~"(PMD length)")
	)

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
ggsave(file.path(OUT_DIR, paste0(OUT_STUB, "_plot_gene_rich_vs_poor.pdf")),
	p2, width = 7.5, height = 4.6)

