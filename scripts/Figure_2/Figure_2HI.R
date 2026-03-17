library(data.table)
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(ggpubr)

read_dmr_bed <- function(path, sample_name=basename(path)) {
  dt <- fread(path, sep="\t", header=FALSE, fill=TRUE, data.table=FALSE)
  names(dt)[1:3] <- c("chr","start","end")
  for (j in 4:ncol(dt)) names(dt)[j] <- paste0("X", j)
  for (j in grep("^X\\d+$", names(dt))) dt[[j]] <- as.numeric(dt[[j]])
  dt$sample <- sample_name
  dt$region_id <- paste(dt$chr, dt$start, dt$end, sep=":")
  dt$mean_beta <- dt$X10
  dt$detected <- is.finite(dt$mean_beta)
  dt
}

files <- c("/project2/rhie_130/suhn/claireas/FFPE_Project/scripts/Figure_2/specDMR/ID138-A9-RED-20230830.avgmeth_cov.array_specDMR.bed", 
"/project2/rhie_130/suhn/claireas/FFPE_Project/scripts/Figure_2/specDMR/ID138_A9_Red.avgmeth_cov.array_specDMR.bed",
"/project2/rhie_130/suhn/claireas/FFPE_Project/scripts/Figure_2/specDMR/ID138-A9-TBL-20230830.avgmeth_cov.array_specDMR.bed",
"/project2/rhie_130/suhn/claireas/FFPE_Project/scripts/Figure_2/specDMR/ID138_A9_TBL.avgmeth_cov.array_specDMR.bed"
)


dmr <- bind_rows(lapply(files, read_dmr_bed))

dmr2 <- dmr %>%
  mutate(
    direction = case_when(
      is.finite(X8) & X8 > 0 ~ "Hyper",
      is.finite(X8) & X8 < 0 ~ "Hypo",
      TRUE ~ NA_character_
    ),
    detected = is.finite(X10),
    Method = case_when(
      str_detect(sample, "-") ~ "Array",
      str_detect(sample, "_") ~ "WGBS"
    ),
    Tissue = case_when(
      str_detect(toupper(sample), "RED") ~ "Normal",
      str_detect(toupper(sample), "TBL|TGR|TGB|TBK") ~ "Tumor",
      TRUE ~ NA_character_
    )
  )

## Supplemental Figure 2B
p_detect_overall <- dmr2 %>%
  group_by(sample) %>%
  summarise(detected_frac=mean(detected), .groups="drop") %>%
  ggplot(aes(x=reorder(sample, detected_frac), y=detected_frac)) +
  geom_col(width=0.65) +
  coord_flip() +
  theme_minimal(base_size=12) +
  labs(title="DMR detectability by sample", x=NULL, y="Fraction detected")

print(p_detect_overall)

df <- dmr2 %>%
  filter(detected, !is.na(direction), !is.na(Tissue)) %>%
  mutate(PairID=str_extract(str_replace_all(toupper(sample), "-", "_"), "ID\\d+_[A-Z]\\d+")) %>%
  group_by(region_id, PairID, Method, direction, Tissue) %>%
  summarise(beta=mean(X10, na.rm=TRUE), .groups="drop") %>%
  pivot_wider(names_from=Tissue, values_from=beta, values_fn=mean) %>%
  filter(is.finite(Normal), is.finite(Tumor)) %>%
  mutate(
    delta_beta = Tumor - Normal,
    group = factor(paste(Method, direction, sep=":"),
                   levels=c("Array:Hyper","Array:Hypo","WGBS:Hyper","WGBS:Hypo"))
  )

## getting the ones detected by both methods
shared_regions <- df %>%
  group_by(region_id) %>%
  filter(n_distinct(Method) == 2) %>%
  pull(region_id) %>%
  unique()

df_shared <- filter(df, region_id %in% shared_regions)

## Figure 2H
ymax_all <- max(df_shared$delta_beta, na.rm=TRUE)
yrange <- ymax_all - min(df_shared$delta_beta, na.rm=TRUE)
comps <- list(
  c("Array:Hyper","Array:Hypo"),
  c("WGBS:Hyper","WGBS:Hypo"),
  c("Array:Hyper","WGBS:Hyper"),
  c("Array:Hypo","WGBS:Hypo")
)
ypos <- ymax_all + seq(0.06, 0.06*length(comps), length.out=length(comps)) * ifelse(yrange==0, 1, yrange)

mean_df <- df_shared %>%
  group_by(group) %>%
  summarise(
    mean_delta = mean(delta_beta, na.rm=TRUE),
    .groups="drop"
  ) %>%
  mutate(
    label = paste0("mean=", sprintf("%.3f", mean_delta)),
    y_pos = ymax_all -0.05 * ifelse(yrange==0, 1, yrange)
    )

p2h <- ggplot(df_shared, aes(x=group, y=delta_beta, fill=Method)) +
  geom_violin(trim=FALSE, alpha=0.6, color=NA) +
  geom_boxplot(width=0.15, outlier.shape=NA, alpha=0.95, color="black") +
  stat_summary(fun=mean, geom="point", shape=18, size=3.5, color="black") +
  geom_text(data=mean_df, aes(x=group, y=y_pos, label=label),
            inherit.aes=FALSE, size=4, fontface="bold", vjust=0) +
  scale_fill_manual(values=c("Array"="#F4A9A8","WGBS"="#89CFF0")) +
  scale_x_discrete(labels=c("Array\nHyper","Array\nHypo","WGBS\nHyper","WGBS\nHypo")) +
  labs(title=expression(bold("Δβ (Tumor - Normal) at detected DMR")),
       x=NULL, y=expression(bold(Delta*beta))) +
  theme_minimal(base_size=14) +
  theme(
    legend.position="none",
    axis.text.x = element_text(size=12, face="bold"),
    axis.text.y = element_text(size=12),
    axis.title.y = element_text(size=14, face="bold"),
    plot.title = element_text(size=16, face="bold")
  ) +
  stat_compare_means(comparisons=comps, method="wilcox.test",
                     label="p.signif", hide.ns=FALSE, tip.length=0.02,
                     p.adjust.method="bonferroni", y.position=ypos, size=5)

print(p2h)

## Figure 2I
dmr_nt <- dmr2 %>%
  filter(!is.na(Tissue)) %>%
  group_by(region_id, Method, Tissue) %>%
  summarise(mean_beta=mean(X10, na.rm=TRUE), .groups="drop") %>%
  pivot_wider(names_from=Tissue, values_from=mean_beta, values_fn=mean) %>%
  filter(is.finite(Normal), is.finite(Tumor))

ggplot(dmr_nt, aes(x=Normal, y=Tumor)) +
  geom_point(alpha=0.25, size=1) +
  geom_abline(slope=1, intercept=0, linetype="dashed") +
  facet_wrap(~Method) +
  coord_equal() +
  theme_minimal(base_size=12) +
  labs(title="Tumor vs Normal mean methylation by method",
       x="Normal (RED) mean β", y="Tumor (TBL) mean β")
