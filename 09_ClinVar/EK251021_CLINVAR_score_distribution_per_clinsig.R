library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)

## PATHS AND SETTINGS ##
base <- "V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/01_PARM/05_CLINVAR/04_PLOTS/"
bin_levels <- c("0-0.1", "0.1-0.3", "0.3-0.5", "above 0.5")

files_cv <- list(paste0(base, "for_plots/noncoding_clinvar_ISM_SNP-predict_motifbreakR-snp0.1_VEP_ANNOTATED_21102025.txt"),
                 paste0(base, "for_plots/pathogenic_noncoding_clinvar_ISM_SNP-predict_motifbreakR-snp0.1_VEP_ANNOTATED_21102025.txt"),
                 paste0(base, "for_plots/benign_noncoding_clinvar_ISM_SNP-predict_motifbreakR-snp0.1_VEP_ANNOTATED_21102025.txt"),
                 paste0(base, "for_plots/vus_noncoding_clinvar_ISM_SNP-predict_motifbreakR-snp0.1_VEP_ANNOTATED_21102025.txt"),
                 paste0(base, "for_plots/other_noncoding_clinvar_ISM_SNP-predict_motifbreakR-snp0.1_VEP_ANNOTATED_21102025.txt"))

files_cv <- setNames(files_cv, c("All", "Pathogenic", "Benign", "VUS", "Other"))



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


create_summary <- function(df, abs_bin_col, filter_name, bin_type_name, file_name) {
  # ISM logic: keep only the highest bin per coord
  df[, ISM_bin := factor(ISM_bin, levels = bin_levels, ordered = TRUE)]
  setorder(df, coord_id, -ISM_bin)
  df <- df[!duplicated(coord_id)]
  
  # Absolute prediction delta summary
  summary_abs <- df %>%
    count(!!sym(abs_bin_col)) %>%
    mutate(
      file = file_name,
      bin_name = bin_type_name,
      abs_bin = as.character(.data[[abs_bin_col]]),
      total = sum(n[!is.na(abs_bin)]),
      abs_percent = round(100 * n / total, 2),
      abs_n = n
    ) %>%
    select(file, bin_name, abs_bin, abs_n, abs_percent)
  
  return(summary_abs)
}

plot_bin <- function(data, bin_type_value, zoom_name, ylim_range, fill_colors) {
  plot_data <- data %>%
    filter(!is.na(abs_bin), bin_name == bin_type_value)
  
  ggplot(plot_data, aes(x = file, y = abs_percent, fill = abs_bin)) +
    geom_bar(stat = "identity") +
    coord_cartesian(ylim = ylim_range) +
    scale_fill_manual(values = fill_colors) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))
}

## GET STATS ##
results_cv <- list()

for (f in names(files_cv)) {
  cat("Reading file:", f, "\n")
  filepath <- files_cv[[f]]
  a <- fread(filepath)
  
  a<- add_absolute_bins(a)
  
  # check if the column coord_id exists
  if (!"coord_id" %in% names(a)) {
    a <- a %>%
      mutate(coord_id = paste0("chr", chr, ":", pos, ":", ref, ":", alt))
  }
  
  # get summary
  cat("Getting summary for file:", f, "\n")
  ism_all <- create_summary(df = a, abs_bin_col = "ISM_bin", 
                            filter_name = "All_variants", bin_type_name = "ISM", file_name = f)
  v_all <- create_summary(df = a, abs_bin_col = "delta_bin", 
                          filter_name = "All_variants", bin_type_name = "delta", file_name = f)
  c_all <- create_summary(df = a, abs_bin_col = "fdelta_bin", 
                          filter_name = "All_variants", bin_type_name = "combined", file_name = f)
  
  # combine the summaries into one summary
  combined_summary <- bind_rows(ism_all, v_all, c_all)
  
  # combine results
  results_cv[[f]] <- combined_summary
  
  cat("Processed:", f, "\n")
  gc()
}

final_cv <- rbindlist(results_cv, fill = TRUE)


## MAKE PLOTS ##
custom_fill <- c("#fb9a99", "#b15928", "#fdbf6f", "#D9D9D9")

ylim_list <- list(ism_low = c(0, 25),ism_high = c(70, 100),
                  delta_low = c(0, 25), delta_high = c(90, 100),
                  f_low = c(0, 25), f_high = c(90, 100))


# clinVar
final_cv$abs_bin <- factor(final_cv$abs_bin, levels = c("above 0.5", "0.3-0.5", "0.1-0.3", "0-0.1"))
final_cv$file <- factor(final_cv$file, levels = c("All", "Benign", "Pathogenic", "VUS", "Other"))

p_high   <- plot_bin(final_cv, "combined", "high", ylim_list$f_high, custom_fill) +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank())
p_low    <- plot_bin(final_cv, "combined", "low", ylim_list$f_low, custom_fill)

abs_plot <- ggarrange(p_high, p_low, 
                      ncol = 1, nrow = 2,
                      align = "v", widths = c(1, 1), heights = c(1, 1.5),
                      common.legend = TRUE, legend = "right")

ggsave(paste0(base, "EK260320_ClinVar_absolute_delta_distribution.pdf"), abs_plot, height = 4, width = 5)


