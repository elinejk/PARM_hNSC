library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)

## PATHS AND SETTINGS ##
base <- "V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/01_PARM/05_CLINVAR/04_PLOTS/"

a <- fread(paste0(base, "for_plots/noncoding_clinvar_ISM_SNP-predict_motifbreakR-snp0.1_VEP_ANNOTATED_21102025.txt"))


## FUNCTIONS ##
add_absolute_bins <- function(df) {
  # get the absolute values
  df$abs_snp_prom_stranded_ALT_value <- abs(df$snp_prom_stranded_ALT_value)
  df$abs_delta <- abs(df$delta)
  
  # assign bins
  df$ISM_bin <- cut(df$abs_snp_prom_stranded_ALT_value, breaks=c(0, 0.1, 0.3, 0.5, Inf),
                    labels=c("0-0.1", "0.1-0.3","0.3-0.5", "above 0.5"),
                    include.lowest = TRUE)
  df$delta_bin <- cut(df$abs_delta, breaks=c(0, 0.1, 0.3, 0.5, Inf),
                      labels=c("0-0.1", "0.1-0.3","0.3-0.5", "above 0.5"),
                      include.lowest = TRUE)
  
  # Add a combined set: where ism is available take ISM else variant
  df$final_delta <- ifelse(is.na(df$snp_prom_stranded_ALT_value), df$delta, df$snp_prom_stranded_ALT_value)
  df$abs_fdelta <- abs(df$final_delta)
  df$fdelta_bin <- cut(df$abs_fdelta, breaks=c(0, 0.1, 0.3, 0.5, Inf),
                       labels=c("0-0.1", "0.1-0.3","0.3-0.5", "above 0.5"),
                       include.lowest = TRUE)
  
  return(df)
}


create_summary <- function(df, abs_bin_col, filter_name, bin_type_name) {
  bin_levels <- c("0-0.1", "0.1-0.3", "0.3-0.5", "above 0.5")
  
  # Perform ISM filtering - keep only the highest ISM_bin per coord_id
  df[, ISM_bin := factor(ISM_bin, levels = bin_levels, ordered = TRUE)]
  setorder(df, coord_id, -ISM_bin)
  df <- df[!duplicated(coord_id)]

  
  # Compute counts per bin per clinical significance (excluding NA bins)
  summary <- df[!is.na(get(abs_bin_col)), .N, by = c(abs_bin_col, "clnsig_clean")]
  
  # Compute total per bin (excluding NAs)
  summary[, total := sum(N), by = abs_bin_col]
  
  # Compute fraction
  summary[, fraction := N / total]
  
  # Rename bin column
  setnames(summary, abs_bin_col, "bin")
  
  # Add metadata columns
  summary[, `:=`(filter = filter_name, bin_type = bin_type_name)]
  
  return(summary)
}


## GET STATS ##
# check if the column coord_id exists
if (!"coord_id" %in% names(a)) {
  a <- a %>%
    mutate(coord_id = paste0("chr", chr, ":", pos, ":", ref, ":", alt))
}

# add absolute bins
a <- add_absolute_bins(a)

# Create summaries for bin types
summary_ISM   <- create_summary(a, "ISM_bin", "all", "ISM")
summary_delta <- create_summary(a, "delta_bin", "all", "variant")
summary_c <- create_summary(a, "fdelta_bin", "all", "combined")


## MAKE PLOTS ##
custom_fill <- c("#72B0AB", "#BCDDD6", "#FFEDD1", "#CFB97E")
summary_c$clnsig_clean <- factor(summary_c$clnsig_clean, levels = c("pathogenic|likely_pathogenic",
                                                                        "benign|likely_benign","VUS", "other"))

cv_dist <- ggplot(summary_c, aes(x = bin, y = fraction, fill = clnsig_clean)) +
  geom_bar(stat = "identity", position = "fill", color = "black") +
  facet_wrap(~ bin_type, ncol = 2) +
  scale_fill_manual(values = custom_fill) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(x = "Absolute prediction score",
       y = "Percentage of bin (%)",
       fill = "Clinical Significance") +
  theme_bw(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


ggsave(paste0(base, "EK260320_ClinVar_distributioninbin.pdf"), cv_dist, height = 5, width = 7)
