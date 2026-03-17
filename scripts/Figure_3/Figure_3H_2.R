library(dplyr)
library(stringr)
library(UpSetR)
library(ggplot2)

bed_files <- c(
  "Fig3A_hyper_cluster_CpGs_cluster1.bed",
  "Fig3A_hyper_cluster_CpGs_cluster2.bed",
  "Fig3A_hyper_cluster_CpGs_cluster3.bed",
  "Fig3A_hyper_cluster_CpGs_cluster4.bed",
  "Fig3A_hyper_cluster_CpGs_cluster5.bed",
  "Fig3A_hyper_cluster_CpGs_cluster6.bed"
)

out_prefix <- "Figure_3H"

cluster_cols <- c(
  "1" = "#66C1A6",
  "2" = "#CF938C",
  "3" = "#D58EC4",
  "4" = "#B6D84B",
  "5" = "#EFCC6B",
  "6" = "#B3B3B3"
)


read_gene_bed <- function(path) {
  bed <- read.table(path, header = FALSE, stringsAsFactors = FALSE,
                    sep = "\t", quote = "", fill = TRUE, comment.char = "")
  colnames(bed)[1:4] <- c("chr", "start", "end", "cpg")
  bed
}

sets <- list()
for (f in bed_files) {
  cl <- stringr::str_match(basename(f), "(cluster\\d+)")[, 2]
  bed <- read_gene_bed(f)
  sets[[cl]] <- unique(na.omit(bed$cpg))
}

sets <- sets[vapply(sets, function(x) length(x) > 0, logical(1))]

up <- as.data.frame(UpSetR::fromList(sets))

old_names <- paste0("cluster", names(cluster_cols))
new_names <- paste0("Cluster ", names(cluster_cols))
colnames(up)[match(old_names, colnames(up), nomatch = 0)] <-
  new_names[match(old_names, colnames(up), nomatch = 0) != 0]

set_order <- new_names[new_names %in% colnames(up)]
bar_cols   <- setNames(unname(cluster_cols[match(set_order, new_names)]), set_order)

p_upsetr <- UpSetR::upset(
  up,
  sets            = rev(set_order),
  keep.order      = TRUE,
  order.by        = "freq",
  nintersects     = 10,
  mainbar.y.label = "Intersection Size",
  sets.x.label    = "CpG per Cluster",
  sets.bar.color  = bar_cols[rev(set_order)],
  main.bar.color  = "black",
  text.scale      = c(2, 1.8, 2, 1.8, 1.8, 1.5)
)

pdf(paste0(out_prefix, "_CpG_overlap_upset_UpSetR.pdf"), width = 10, height = 6)
print(p_upsetr)
dev.off()
