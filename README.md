## Whole Genome DNA methylation array and sequencing data from Macrodissected Prostate Cancer tissue regions reveals DNA methylation signatures

## Authors
Stevens, Claire; Gonzalez-Smith, Leonardo; Stensrud, Colton; Wu, Zexun; Ranjith, Divya; Mack, Jenaye; Buxbaum, Sarah; Falzarano, Sara M; Rhie, Suhn K

## Citation
Whole Genome DNA methylation array and sequencing data from Macrodissected Prostate Cancer tissue regions reveals DNA methylation signatures. _Manuscript In Submission_

## Datasets
All of data generated in this study have been submitted to the NCBI GEO under accession number GSE324747, GSE324748, and GSE324749.

## Figures
## **Figure 1. Study Overview**
### **1A.Study Workflow.**
### **1B.Distribution of patient tumor global Gleason Score for unique patients.**
### **1C.Gleason Pattern distribution of tumor (n = 70) and normal regions (n = 18) included in DNA methylation EPIC arrays studies.**
### **1D.Gleason Pattern distribution of tumor (n = 67) and normal regions (n = 4) included in Whole-Genome Bisulfite Sequencing studies.**

## **Figure 2. EPIC array data and WGBS data obtained from the same DNA reveals array bias at hypomethylated loci.**
### **2A. The number of CpG that passed QC for each EPIC array (gray) data that are covered by WGBS (blue, coverage >= 5) from the same DNA sample (n = 12 pairs).**
### **2B. The percentage of intermediate values (0.3 < β < 0.7) for paired DNA samples for both EPIC array and WBGS.**
### **2C. Q–Q plot comparing DNA methylation beta-value distributions between array and WGBS for sample ID138 Tumor.**
### **2D. Boxplot of the fraction of CpGs covered for each paired sample for both array and WGBS data for all CpGs.**
### **2E. Representative β-distributions across one DNA methylation array and WGBS sample from the same DNA for ID138 Tumor.**
### **2F. Violin plot of the ∆β detected at DMR discovered from paired normal and tumor EPIC Array and WGBS data from ID138.**
### **2G. Scatterplot depicting the dispersion between normal and tumor DMR DNA methylation between ID138 normal and tumor tissue regions**

## **Figure 3. Hypermethylated sites identified through DNA methylation arrays associated with molecular subtype-specific pathways.**
### **3A. Array hypermethylated CpG (n = 44,996) overlapped with cis-regulatory elements defined by ChIP-seq data obtained from prostate cancer cell lines and tissues..**
### **3B. Gene-set overrepresentation analysis for GO Biological Processes discovered from 44,996 hypermethylated loci between normal and tumor array data.**
### **3C. Motif analysis at H3K27ac sites that are found at hypermethylated CpGs found across all samples (n = 3556)..**
### **3D. Unsupervised hierarchical clustering of top 5000 most variable hypermethylated CpG in EPIC array tumor samples relative to normal EPIC array samples (n = 126)..**
To perform the clustering, we followed the following steps, starting from a beta matrix ```dat```, with columns as samples and rows as CpG:
```
dT <- dist(t(dat))
hc_tum  <- fastcluster::hclust(dT, method = "ward.D2")
ord_tum <- colnames(Xt)[hc_tum$order]
k_col <- 4
tum_clusters <- cutree(hc_tum, k = k_col)[ord_tum]
tum_clusters <- match(tum_clusters, unique(tum_clusters))
names(tum_clusters) <- ord_tum
```
The ```tum_clusters``` object lists out the clustering groups for each sample. And then, to plot the heatmap:
```
ht <- pheatmap::pheatmap(
                dat,
                cluster_rows = FALSE,
                cluster_cols = FALSE,
                gaps_col = if (length(ord_norm)) length(ord_norm) else NULL,
                show_colnames = TRUE,
                angle_col = 90,
                fontsize_col = 6,
                show_rownames = FALSE,
                border_color = NA,
                silent = TRUE
        )
```

### **3E. Percentage of tumor tissue region Gleason Patterns according to cluster.**
To calculate p value, we performed the chi-square test by using ```stats::chisq.test``` function as below:
```
pval <- stats::chisq.test(tab)$p.value
```
The ```tab``` object was formaated in below way:
```
tab
#cluster 3+3 3+4 4+3 4+4 4+5 5+4 5+5
#      1   0   5   3   0   1   0   1
#      2   0   1   3   1   3   1   0
#      3   2  13   4   1   0   0   0
#      4   3  11   8   5   1   0   0
```
The rownames of ```tab``` is cluster number. Each column represents the Gleason Patterns group and each cell represents the number of samples.
### **3F. Percentage of ERG statuses of tumor tissue regions according to cluster.**
The p value calculation method is same as 3E.
### **3G. Barplot of the fraction of hypermethylated CpGs found from array within each tumor cluster.**
### **3H. Upset plot of genes with hypermethylated loci found within promoter regions of each cluster.**
### **3I. Genome browser visualization of CpG methylation levels across the SFRP5 locus in representative samples from ERG-negative (Cluster 4, red) and ERG-positive (Cluster 6, green) tumors.**

## **Figure4. Hypomethylated regions identified through WGBS are associated with tumor progression and molecular subtype.**
### **4A. Hypomethylated CpG within DMR (820,383) overlapped with cis-regulatory elements defined by ChIP-seq data obtained from prostate cancer cell lines and tissues.**
### **4B. Gene-set overrepresentation analysis for GO biological processes for genes discovered from hypomethylated DMR between normal and tumor array data.**
### **4C. Motif analysis of the hypomethylated DMR at enhancer sequences..**
### **4D. Unsupervised clustering of top 5000 most variable hypomethylated DMR.**
The clustering and heatmap plotting methods are same as 3D.
### **4E. Percentage of tumor tissue region Gleason Patterns according to cluster.**
The p value calculation method is same as 3E.
### **4F. Percentage of ERG statuses of tumor tissue regions according to cluster.**
The p value calculation method is same as 3E.
### **4G. Bar plot of the fraction of hypomethylated DMR that are within each cluster.**
### **4H. Ordinal logistic regression analysis of the decrease in methylation at severity-related DMR 2745.**
To perform ordinal logistic regression for each DMR, we used ```MASS::plor``` function:
```
fit <- MASS::polr(y ~ x, data = dat, Hess = TRUE, method = "logistic", control = list(maxit = 200))
```
The ```dat``` was formatted as below:
```
head(dat)
#           x   y
#  0.05251191 4+4
# -0.14591339 3+4
#  0.61912947 3+4
# -0.25739378 3+4
#  1.36796781 4+3
# -2.30936864 3+3
```
The ```x``` column represents the scaled beta values for each DMR per sample. The ```y``` column represents the Gleason Patterns of samples.
### **4I. Predicted Probability curve derived from the ordinal logistic regression analysis for DMR 2745..**
### **4J. Genome browser visualization of severity-related DMR 2745 identified through ordinal logistic regression analysis and their overlap with common repeat regions.**
### **4K. Boxplots show the distribution of AUC values for hypomethylated and hypermethylated DMRs.**
### **4L. Box and violin plots of an ERG-status-specific DMR 641.**
### **4M. Genome browser visualization of ERG-specific DMR near the transcription start site of CD1A.**

## **Figure5. PCa-specific Partially Methylated Domains methylation levels are associated with clincopathological severity.**
### **5A. Identification of PMD obtained from MMSeekR for 67 WGBS Prostate tumor regions identified 2894 PCa-specific PMD found across two-thirds of all tumor region samples.**
### **5B. Annotation of previously-identified hypomethylated DMR located within and outside PMD.**
### **5C. Genome browser viewer of a common PCa PMD.**
### **5D. PMD length according to the gene density calculated by dividing the number of genes per transformed Mb size of PMD.**
### **5E. Results per-PMD for the ordinal logistic regression analysis where –log10(p) > 3 (black dashed line) and regression coefficient > 1 (red lines).**
### **5F. Representative analysis of two progression-specific PCa PMD and a progression-specific DMR located within the PMD (Wilcoxon rank-sum test; p < 0.5; ** p < 0.01).**
For the ordinal regression analysis, please refer to 4H.
### **5G. Predicted Probability curve derived from the ordinal logistic regression analysis for PMD 383.**
### **5H. Genome browser visualization methylation values of tumor samples at the genomic locations for progression-specific PMD.**
### **5I. Genomic bins (1 Mb) classified according to the number of PMDs within a given region.**
Please check the script ```Figure_5IJ.R```.
### **5J. Histogram of the distribution of PMDs across 1,000 chromosome-constrained permutations**
Please check the script ```Figure_5IJ.R```.

## **Figure6. Classification of PMD distinguish late-lost, early-lost, and molecular subtype-specific PMD.**
### **6A. Schematic for identification of early (n = 80), stepwise (n = 96) and late (n = 131) -lost PMD (* pval < 0.05).**
### **6B. Distribution of feature mass across centromere-telomere distance by group.**
To calculate centromere/telomere proximity score, please refer to the script ```get_proximity_vectors.R```. To use:
```
#you need to provide a gr object
my_gr
#GRanges object with 80 ranges and 0 metadata columns:
#       seqnames              ranges strand
#          <Rle>           <IRanges>  <Rle>
#   [1]     chr1     3916459-4590602      *
#   [2]     chr1     4622099-4708525      *

source("get_proximity_vectors.R")
cyto_dt <- fread(
        "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz",
        header = FALSE, col.names = c("chr", "start0", "end", "band", "gieStain"))
cyto <- GRanges( 
        seqnames = cyto_dt$chr,
        ranges   = IRanges(start = cyto_dt$start0 + 1L, end = cyto_dt$end),
        band     = cyto_dt$band,
        gieStain = cyto_dt$gieStain)
my_pw <- get_proximity_vectors(my_gr, cyto, weight = "bp")

head(my_pw)
#p      w
#       <num>  <int>
#1: 0.9650491 674144
#2: 0.9616655  86427)
```
The first column ```p``` is the proximity score and the second column ```w``` is the length of each input region.

### **6C. Boxplot for log10(PMD length) according to PMD classification**
### **6D. Representative ordinal logistic regression analysis of early, late, and stepwise PMD.**
### **6E. Genome browser viewer of representative early, late, and stepwise PMDs.**
### **6F. Representative genome browser visualization of ERG-specific PMD.**
### **6G. Ordinal logistic regression analysis of methylation increases relative to ERG status at ERG-specific PMD 277.**
### **6H. Ordinal logistic regression analysis of methylation values at ERG-specific PMD 277 according to progression.**
