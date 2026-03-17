library(tidyverse)
library(dplyr)
library(tidyr)
library(ggplot2)

t14 <- theme_minimal(base_size=14) +
  theme(
 axis.text  = element_text(size=14, face="bold", color="black"),
 axis.title = element_text(size=14, face="bold", color="black"),
 plot.title = element_text(size=14, face="bold", color="black", hjust=0.5),
 plot.subtitle  = element_text(size=12, face="bold", color="black", hjust=0.5),
 legend.text = element_text(size=14, face="bold", color="black"),
 legend.title   = element_text(size=14, face="bold", color="black"),
 panel.background = element_rect(fill="white"),
 panel.grid.major.y  = element_line(color="grey"),
 panel.grid.major.x  = element_blank(),
 axis.ticks.x = element_line(linewidth=1.5, color="black"),
 axis.ticks.length.x = unit(0.3, "cm"),
 axis.ticks.y = element_blank()
  )
df <- read_csv("array_wgbs_qc.csv") %>%
  dplyr::rename(
 sample = ID,
 total_cpg_array = total_array_CpG,
 cpg_passed_qc_array = Epic_array_qc,
 cpg_count_5 = n_shared,
 corr_5 = pearson_r,
 corr_5_di = pearson_r_dich
  ) %>%
  mutate(
 type = ifelse(grepl("(?i)red", sample), "RED", "TBL"),
 sample = case_when(
   grepl("(?i)red", sample) ~ paste0(str_extract(sample, "ID\\d+"), " Normal"),
   TRUE ~ paste0(str_extract(sample, "ID\\d+"), " Tumor")
 )
  ) %>%
  arrange(cpg_count_5) %>%
  mutate(sample=factor(sample, levels=sample))

max_cpg <- max(df$total_cpg_array, na.rm=TRUE)


Figure_2A <- ggplot(df, aes(x = sample)) +
  
  geom_col(
 aes(y = total_cpg_array, fill = "Total EPIC CpGs"),
 alpha = 0.7, width = 0.95
  ) +
  
  geom_col(
 aes(y = cpg_passed_qc_array, fill = "Array CpGs passing QC"),
 alpha = 0.8, width = 0.75
  ) +
  
  geom_col(
 aes(y = cpg_count_5, fill = "Array Values Covered with Count >= 5"),
 alpha = 0.9, width = 0.55
  ) +
  
  geom_point(aes(y = corr_5 * max_cpg, color = "β value Pearson Correlation"), size = 1.5) +
  geom_line(aes(y = corr_5 * max_cpg, color = "β value Pearson Correlation", group = 1), linewidth = 0.6) +
  geom_point(aes(y = corr_5_di * max_cpg, color = "Dichotomized β Pearson Correlation"), size = 1.5) +
  geom_line(aes(y = corr_5_di * max_cpg, color = "Dichotomized β Pearson Correlation", group = 1), linewidth = 0.6) +
  
  scale_fill_manual(
 name = "CpG categories",
 values = c(
   "Array CpGs passing QC" = "grey65",
   "Array Values Covered with Count >= 5" = "steelblue"
 )
  ) +
  
  scale_color_manual(
 name = "Correlation",
 values = c(
   "β value Pearson Correlation"   = "firebrick",
   "Dichotomized β value Pearson Correlation" = "red"
 )
  ) +
  
  scale_y_continuous(
 name = "Number of CpGs",
 sec.axis = sec_axis(~ . / max_cpg,
     name = "Correlation coefficient (WGBS count ≥ 5)")
  ) +
  
  guides(
 fill  = guide_legend(nrow = 3, byrow = TRUE, order = 1),
 color = guide_legend(nrow = 2, byrow = TRUE, order = 2)
  ) +
  theme_bw() +
  theme(
 axis.text  = element_text(color = "black", face = "bold", size = 14),
 axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 14),
 axis.title  = element_text(color = "black", face = "bold", size = 14),
 axis.title.y.right = element_text(color = "firebrick", face = "bold", size = 14),
 legend.text = element_text(color = "black", face = "bold", size = 14),
 legend.title  = element_text(color = "black", face = "bold", size = 14),
 plot.title = element_text(color = "black", face = "bold"),
 panel.grid.major.x = element_blank(),
 legend.key.size = unit(0.5, "cm"),
 legend.position = "top",
 legend.justification   = "left",
 legend.direction  = "vertical",
 legend.box  = "vertical",
 legend.box.just = "left"
  ) +
  xlab(NULL)


geom_col(aes(y = cpg_count_5, fill = type))

scale_fill_manual(values = c(TBL = "steelblue", RED = "darkorange"))


df_long <- df %>%
  dplyr::select(sample,
  pct_Intermediate_values_array,
  pct_Intermediate_values_WGBS) %>%
  pivot_longer(
 cols = starts_with("pct_Intermediate_values"),
 names_to = "method",
 values_to = "pct_intermediate"
  ) %>%
  dplyr::mutate(
 method = case_when(
   method == "pct_Intermediate_values_array" ~ "Array",
   method == "pct_Intermediate_values_WGBS"  ~ "WGBS"
 )
  )


ggplot(df_long, aes(x = method, y = pct_intermediate, group = sample)) +
  geom_line(alpha = 0.4) +
  geom_point(size = 2) +
  theme_minimal(base_size = 13) +
  labs(
 title = "Intermediate Beta Values: Paired Comparison",
 x = "Method",
 y = "Percent Intermediate"
  )+
  t14
