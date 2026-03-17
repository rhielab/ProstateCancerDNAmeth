clinical_metrics <- read.delim("/project2/rhie_130/suhn/claireas/FFPE_Project/scripts/clinicopathological.variables.tsv", fill = T)

clinical_metrics$method <- c(rep("Array", 70), rep("WGBS", 167))
data.frame(clinical_metrics$ARRAY_SAMPLES, clinical_metrics$method)
normalize_erg <- function(v) {
  v0 <- str_trim(tolower(as.character(v)))
  canon <- dplyr::case_when(
    v0 %in% c("neg","both neg") ~ "Negative",
    v0 %in% c("pos","weak pos") ~ "Positive",
    v0 %in% c("focally pos","weak focal pos","weak focal positive") ~ "Focal Positive",
    v0 %in% c("nd") ~ "ND",
    v0 %in% c("n/a","na") ~ "ND",
    TRUE ~ "ND"
  )
  factor(canon, levels = c("Negative","Focal Positive","Positive","ND"))
}
clinical_metrics$ERG <- normalize_erg(clinical_metrics$ERG_IHC)
clinical_metrics$ERG <- factor(clinical_metrics$ERG, levels = c("Negative","Focal Positive","Positive"))


