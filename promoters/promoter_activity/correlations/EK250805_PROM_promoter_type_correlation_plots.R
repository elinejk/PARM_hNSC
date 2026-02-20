library(patchwork)
library(ggplot2)
library(data.table)
library(tidyverse)


## PREPARE FILES ##
# Read in the correlation results for the test set
df <- fread("V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/02_promoter_predictions/02_test_set/EK250915_hNPC_m300_p100_correlations_1perc-qt_pseudocount.txt")


# Subset for CAGE and SuRE promoter expression
cs <- df[df$y_var == "CAGE_mean_TMP_NPCs" | df$y_var == "mean_Log2RPM_hNPC", ]


# Subset for RNAseq and microarray expression
rna_cor_cols <- c("bs_moye_mean_rpkm", "bs_pcw_mean_rpkm","bs_mean_RPKM_8pcw","bs_mean_RPKM_9pcw","bs_mean_RPKM_12pcw","bs_mean_RPKM_13pcw",
                  "bs_mean_RPKM_16pcw","bs_mean_RPKM_17pcw","bs_mean_RPKM_19pcw","bs_mean_RPKM_21pcw","bs_mean_RPKM_24pcw",
                  "bs_mean_RPKM_25pcw","bs_mean_RPKM_26pcw","bs_mean_RPKM_35pcw","bs_mean_RPKM_37pcw")

ma_cor_cols <- c( "bs_mean_expr_all_moye", "bs_mean_expr_all_pcw","bs_mean_expr_8pcw","bs_mean_expr_9pcw","bs_mean_expr_12pcw",
                  "bs_mean_expr_13pcw","bs_mean_expr_16pcw","bs_mean_expr_17pcw","bs_mean_expr_19pcw","bs_mean_expr_21pcw",
                  "bs_mean_expr_24pcw", "bs_mean_expr_25pcw","bs_mean_expr_26pcw")

rna <- df[df$y_var %in% rna_cor_cols & df$group == "All",]
ma <- df[df$y_var %in% ma_cor_cols & df$group == "All",]



## MAKE CAGE AND SURE PLOTS ##
cs <- cs[!cs$group == "chromHMM_region" & !cs$group == "All", ]

# Get the unique groups
groups <- unique(cs$group)

# Set order of the categories
cs$subgroup <- factor(cs$subgroup, levels = c("Low-CpG", "High-CpG", "TRUE", "FALSE",
                                              "low", "high", "0 - 0.25", "0.25 - 0.5", "0.5 - 0.75", "0.75 - 1",
                                              "Not detected", "Detected in single", "Detected in some", 
                                              "Detected in many", "Detected in all"))

# Make the plots for each group split on subgroup and put them in a list
plot_list <- map(groups, function(g) {
  df_g <- cs %>% filter(group == g)
  
  p <- ggplot(df_g, aes(x = subgroup, y = correlation, fill = x_var)) +
    geom_col(position = position_dodge(width = 0.7), width = 0.6) +
    coord_flip() +
    labs(x = NULL, y = "Correlation", title = g) +
    scale_fill_manual(values=c("#000000", "#939598")) +
    scale_y_continuous(limits = c(0, 1)) +  
    facet_grid(~ y_var) +
    theme_bw() +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          legend.position = "right")
  
  list(plot = p, n_subgroups = length(unique(df_g$subgroup)))
})

# Extract plots, get (normalized) heights
plots <- map(plot_list, "plot")
heights <- map_dbl(plot_list, "n_subgroups")
heights_scaled <- heights / max(heights)


# Combine plots using patchwork and save
combined_plot <- wrap_plots(plots, ncol = 1, heights = heights_scaled) 
combined_plot

ggsave("V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/02_promoter_predictions/02_test_set/EK250915_hNPC_m300_p100_correlations_1perc-qt_pseudocount_CAGE_SuRE.pdf", combined_plot,
       width = 10, height = 15)



## MAKE RNASEQ AND MICROARRAY PLOTS ##
# Plot RNA seq
rna[, y_var := factor(y_var, levels = rev(rna_cor_cols))]
r_plot <- ggplot(rna, aes(x = correlation, y = y_var, color = x_var)) +
  geom_point(size = 3) +
  labs(x = "pearson correlation", y = "Variable", title = "RNA-seq") +
  scale_color_manual(values=c("#000000", "#939598")) +
  xlim(0, 0.5) +
  theme_bw() +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        legend.position = "bottom")



# Plot microarray
ma[, y_var := factor(y_var, levels = rev(ma_cor_cols))]
m_plot <- ggplot(ma, aes(x = correlation, y = y_var, color = x_var)) +
  geom_point(size = 3) +
  labs(x = "pearson correlation", y = "Variable", title = "Microarray") +
  scale_color_manual(values=c("#000000", "#939598")) +
  xlim(0, 0.5) +
  theme_bw() +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        legend.position = "bottom")


# Combine with patchwork and save
pcw_plot <- wrap_plots(r_plot, m_plot, nrow = 1) 
pcw_plot


ggsave("V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/02_promoter_predictions/02_test_set/EK250915_hNPC_m300_p100_correlations_1perc-qt_pseudocount_FETAL-EXPRESSION.pdf", pcw_plot,
       width = 10, height = 8)
