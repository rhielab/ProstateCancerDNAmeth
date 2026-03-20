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
