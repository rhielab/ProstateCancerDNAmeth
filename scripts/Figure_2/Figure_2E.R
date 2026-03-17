## this is to determine the coverage at specific features

library(dplyr)

df <- read.csv("cre_feature_coverage_stats.csv")

df2 <- df %>%
	mutate(
		WGBS_frac	= CpG_Count_greater_5 / no_CpGs,
		Array_frac = Array_number / no_CpGs,
		log2_ratio = log2((Array_number + 1) / (CpG_Count_greater_5 + 1))
	)

library(ggplot2)

df_long <- df2 %>%
	dplyr::select(Patient_ID, Regulatory_Element, WGBS_frac, Array_frac) %>%
	tidyr::pivot_longer(
		cols = c(WGBS_frac, Array_frac),
		names_to = "Platform",
		values_to = "Fraction_CpGs"
	)

df_long <- df_long %>%
	mutate(
		Regulatory_Element = gsub("_", " ", Regulatory_Element)
	)

element_order <- c(
	"All",
	"Promoter",
	"Distal Enhancer",
	"Insulator",
	"CGI",
	"LINE",
	"SINE",
	"LTR"
)

df_long <- df_long %>%
	filter(Regulatory_Element != "Proximal Enhancer") %>%
	mutate(Regulatory_Element = factor(Regulatory_Element, levels = element_order))

df_long <- df_long %>%
	mutate(
		Regulatory_Element = factor(Regulatory_Element, levels = element_order)
	)
df_long$Platform[df_long$Platform == "Array_frac"] <- "Array"
df_long$Platform[df_long$Platform == "WGBS_frac"] <- "WGBS"

## Figure 2E
p <- ggplot(df_long, aes(Regulatory_Element, Fraction_CpGs, fill = Platform)) +
	geom_boxplot(outlier.shape = NA, alpha = 0.7) +
	geom_jitter(width = 0.15, size = 1, alpha = 0.5) +
	scale_y_continuous(labels = scales::percent_format()) +
	theme_bw() +
	labs(
		y = "Fraction of CpGs covered",
		x = NULL,
		title = "CpG coverage"
	)+
	theme_bw(base_size = 13)

p + scale_fill_manual(values = c(
	"Array" = "#F4A9A8", "WGBS" = "#89CFF0"
))+
	theme(
	axis.text = element_text(size=14, face="bold", color="black"),
	axis.text.x = element_text(size=14, face="bold", color="black", angle=45, hjust=1, vjust=1),
	axis.title = element_text(size=14, face="bold", color="black"),
	plot.title = element_text(size=14, face="bold", color="black", hjust=0.5),
	plot.subtitle = element_text(size=12, face="bold", color="black", hjust=0.5),
	legend.text= element_text(size=14, face="bold", color="black"),
	legend.title = element_text(size=14, face="bold", color="black"),
	panel.background = element_rect(fill="white"),
	panel.grid.major.y = element_line(color="grey"),
	panel.grid.major.x = element_blank(),
	axis.ticks.x = element_line(linewidth=1.5, color="black"),
	axis.ticks.length.x = unit(0.3, "cm"),
	axis.ticks.y = element_blank()
	#plot.margin = margin(5, 5, 30, 5)	# give extra bottom margin so labels aren't clipped
)

stats <- df2 %>%
	group_by(Regulatory_Element) %>%
	summarise(
		p = wilcox.test(Array_frac, WGBS_frac, paired = TRUE)$p.value
	)
