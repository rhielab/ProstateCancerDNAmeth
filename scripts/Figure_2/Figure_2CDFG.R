library(data.table)
library(RColorBrewer)
library(ggplot2)
library(dplyr)

## usage: this_script.R split_array.sorted.bed min5reads.biscuitCGmerged.bed 5 filter_bedfile.bed name_of_filter

args = commandArgs(trailingOnly=TRUE)

sample <- tools::file_path_sans_ext(basename(args[1]))
sample <- sub("\\.sorted$", "", sample)
message("Sample: ", sample)

bedfile <- if (length(args) >= 4) args[4] else NA
bed_label <- if (length(args) >= 5) args[5] else ""

# read array bed (4 col: chr, start, end, methylation)
array.comp <- fread(args[1], sep='\t', header=FALSE,
        col.names=c("CpG_chrm","CpG_start","CpG_end","Methylation_Level"))
array.comp <- as.data.frame(array.comp)
array.comp$Method <- "Array"

# read WGBS bed (8 col)
sample_bed <- fread(args[2], sep='\t', header=FALSE,
        col.names=c("CpG_chrm","CpG_start","CpG_end","Get","Rid","Of","Methylation_Level","Count"))
sample_bed_2 <- as.data.frame(sample_bed[, c(1,2,3,7)])
sample_bed_2$Method <- "WGBS"

message("Array CpGs: ", nrow(array.comp))
message("WGBS CpGs: ", nrow(sample_bed_2))

# clean 1-to-1 merge of array and WGBS on exact coordinates
test_merge <- merge(array.comp, sample_bed_2, by=c("CpG_chrm","CpG_start","CpG_end"))
message("Shared CpGs genome-wide: ", nrow(test_merge))

# subset to regions if bedfile provided
if (!is.na(bedfile) && file.exists(bedfile)) {
        bed_subset <- fread(bedfile, header=FALSE, sep="\t", select=1:3)
        setnames(bed_subset, c("CpG_chrm","CpG_start","CpG_end"))
        bed_subset <- as.data.table(bed_subset)
        setkey(bed_subset, CpG_chrm, CpG_start, CpG_end)

        test_merge_dt <- as.data.table(test_merge)
        setkey(test_merge_dt, CpG_chrm, CpG_start, CpG_end)
        combined.to.compare <- as.data.frame(foverlaps(test_merge_dt, bed_subset, type="within", nomatch=0))
        message("Shared CpGs in ", bed_label, ": ", nrow(combined.to.compare))
} else {
        combined.to.compare <- test_merge
}

# build final for beta distribution plot
final <- rbind(
        data.frame(Methylation_Level=combined.to.compare$Methylation_Level.x, Method="Array"),
        data.frame(Methylation_Level=combined.to.compare$Methylation_Level.y, Method="WGBS")
)

t14 <- theme_minimal(base_size=14) +
        theme(
                axis.text = element_text(size=14, face="bold", color="black"),
                axis.title = element_text(size=14, face="bold", color="black"),
                plot.title = element_text(size=14, face="bold", color="black", hjust=0.5),
                plot.subtitle = element_text(size=12, face="bold", color="black", hjust=0.5),
                legend.text = element_text(size=14, face="bold", color="black"),
                legend.title = element_text(size=14, face="bold", color="black"),
                panel.background = element_rect(fill="white"),
                panel.grid.major.y = element_line(color="grey"),
                panel.grid.major.x = element_blank(),
                axis.ticks.x = element_line(linewidth=1.5, color="black"),
                axis.ticks.length.x = unit(0.3, "cm"),
                axis.ticks.y = element_blank()
        )

# filenames
betaplotname <- paste0("Scatterplot.Array.WGBS.beta.dist.", sample,
        if (nzchar(bed_label)) paste0(".", bed_label) else "", ".pdf")
scatteplotname <- paste0("Scatterplot.Array.WGBS.", sample, ".Count.", args[3],
        if (nzchar(bed_label)) paste0(".", bed_label) else "", ".pdf")
qqplotname <- paste0(sample, "_QQplottest",
        if (nzchar(bed_label)) paste0(".", bed_label) else "", ".pdf")

# beta distribution plot
beta_density_plot <- ggplot(final, aes(x=Methylation_Level, color=Method, fill=Method)) +
        geom_histogram(aes(y=0.5*after_stat(density)), alpha=0.5, binwidth=0.08, position="identity") +
        xlab("Methylation Level (Beta Value)") +
        ylab("Normalized Count") +
        ggtitle(sample) +
        scale_color_manual(labels=c("Epic array","WGBS"), values=c("brown1","deepskyblue3")) +
        scale_fill_manual(labels=c("Epic array","WGBS"), values=c("brown1","deepskyblue3")) +
        t14 +
        theme(legend.position='top', legend.justification='left')

ggsave(beta_density_plot, filename=betaplotname, width=7, height=7, limitsize=FALSE)

# scatterplot
message("Scatterplot CpGs: ", nrow(combined.to.compare))
original.no <- nrow(combined.to.compare)
combined.to.compare <- na.omit(combined.to.compare)
without.na.no <- nrow(combined.to.compare)

cutoff <- as.numeric(args[3])
shared <- nrow(combined.to.compare)
c <- cor(combined.to.compare$Methylation_Level.x, combined.to.compare$Methylation_Level.y)
res <- cor.test(combined.to.compare$Methylation_Level.x, combined.to.compare$Methylation_Level.y, method="pearson")
p_value <- res$p.value

scatterplot_comp_plot <- ggplot(combined.to.compare, aes(Methylation_Level.x, Methylation_Level.y)) +
        geom_bin2d(bins=20, drop=FALSE) +
        scale_fill_gradientn(colors=c("white", blues9), trans="log10", na.value="white") +
        xlab("Array") +
        ylab("WGBS") +
        ggtitle(paste("Heatmap Scatterplot of Methylation Fraction", sample, sep="\n"),
                subtitle=sprintf("Corr. Coef = %.3f; P-value = %.3f; Shared CpGs = %.0f\nOverlaps = %.0f; WithoutNAs = %.0f",
                        c, p_value, shared, original.no, without.na.no)) +
        t14

ggsave(scatterplot_comp_plot, filename=scatteplotname, width=7, height=7)

# qq plot
array.qq <- combined.to.compare %>%
        transmute(key=paste0(CpG_chrm,":",CpG_start,":",CpG_end),
                beta_array=as.numeric(Methylation_Level.x))

wgbs.qq <- combined.to.compare %>%
        transmute(key=paste0(CpG_chrm,":",CpG_start,":",CpG_end),
                beta_wgbs=as.numeric(Methylation_Level.y))

qq_join <- inner_join(array.qq, wgbs.qq, by="key") %>%
        filter(is.finite(beta_array), is.finite(beta_wgbs),
                beta_array >= 0 & beta_array <= 1, beta_wgbs >= 0 & beta_wgbs <= 1)

message("Matched CpGs for Q-Q: ", nrow(qq_join))

probs <- seq(0, 1, length.out=10000)
qq_df <- data.frame(
        q_array = as.numeric(quantile(qq_join$beta_array, probs=probs, na.rm=TRUE)),
        q_wgbs = as.numeric(quantile(qq_join$beta_wgbs, probs=probs, na.rm=TRUE))
)

beta_qq_plot <- ggplot(qq_df, aes(x=q_array, y=q_wgbs)) +
        geom_point(alpha=0.5, size=0.8) +
        geom_abline(slope=1, intercept=0, linetype="dashed", linewidth=0.6) +
        coord_equal() +
        labs(title=paste0(sample, ": Array vs WGBS beta Q-Q"),
                subtitle=paste0("Matched CpGs: ", nrow(qq_join)),
                x="Array beta quantiles", y="WGBS beta quantiles") +
        t14

ggsave(beta_qq_plot, filename=qqplotname, width=7, height=7)

