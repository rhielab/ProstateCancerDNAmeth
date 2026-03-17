library(data.table)
library(dplyr)
library(stringr)

## read a PMD bedgraph (4-column: chr start end fraction)
read_bedgraph <- function(file_path) {
	bed1 <- fread(file = file_path, sep = "\t", header = FALSE)
	colnames(bed1) <- c("chr", "start", "end", "fraction")
	file_suffix <- basename(file_path)
	colnames(bed1)[4] <- paste(colnames(bed1)[4], file_suffix, sep = "_")
	return(bed1)
}

## read a DMR bedgraph (drops columns 4-9, keeps chr start end fraction)
read_bedgraph_DMR <- function(file_path) {
	bed1 <- fread(file = file_path, sep = "\t", header = FALSE, drop = c(4:9))
	colnames(bed1) <- c("chr", "start", "end", "fraction")
	file_suffix <- basename(file_path)
	colnames(bed1)[4] <- paste(colnames(bed1)[4], file_suffix, sep = "_")
	return(bed1)
}

## merge a list of PMD bedgraphs into a wide matrix (one column per sample)
get_matrix <- function(x) {
	bedgraphs <- lapply(x, read_bedgraph)
	bedgraphs <- Filter(Negate(is.null), bedgraphs)
	merged.tumor <- Reduce(function(a, b) merge(a, b, by = c("chr", "start", "end"), all = TRUE), bedgraphs)
	colnames(merged.tumor) <- sub(".avgmeth.*.PMDs.bed*", "", colnames(merged.tumor))
	colnames(merged.tumor) <- sub("fraction_*", "", colnames(merged.tumor))
	PMD <- paste0("PMD_", seq_len(nrow(merged.tumor)))
	merged.tumor <- cbind(PMD, merged.tumor)
	return(merged.tumor)
}

## merge a list of DMR bedgraphs into a wide matrix
get_matrix_DMR <- function(x) {
	bedgraphs <- lapply(x, read_bedgraph_DMR)
	bedgraphs <- Filter(Negate(is.null), bedgraphs)
	merged.tumor <- Reduce(function(a, b) merge(a, b, by = c("chr", "start", "end"), all = TRUE), bedgraphs)
	colnames(merged.tumor) <- sub(".avgmeth.*.DMRs*.bed*", "", colnames(merged.tumor))
	colnames(merged.tumor) <- sub("fraction_*", "", colnames(merged.tumor))
	DMR <- paste0("DMR_", seq_len(nrow(merged.tumor)))
	merged.tumor <- cbind(DMR, merged.tumor)
	return(merged.tumor)
}

## extract numeric matrix from merged bedgraph data.frame (keeps NAs)
get_matrix_numeric_keepna <- function(x) {
	numeric.merged <- sapply(x[, -c(1:4)], as.numeric)
	as.matrix(numeric.merged, drop = FALSE)
}

## normalise ERG IHC values to a clean factor
normalize_erg <- function(v) {
	v0 <- str_trim(tolower(as.character(v)))
	canon <- dplyr::case_when(
		v0 %in% c("neg", "both neg") ~ "Negative",
		v0 %in% c("pos", "weak pos") ~ "Positive",
		v0 %in% c("focally pos", "weak focal pos", "weak focal positive") ~ "Focal Positive",
		v0 %in% c("nd", "n/a", "na") ~ "ND",
		TRUE ~ "ND"
	)
	factor(canon, levels = c("Negative", "Focal Positive", "Positive", "ND"))
}
