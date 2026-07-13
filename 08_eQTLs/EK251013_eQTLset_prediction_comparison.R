library(data.table)
library(dplyr)
library(tidyr)
library(purrr)

## PATHS ##
basepath <- "V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/01_PARM/06_eQTLs/01_COMBINED_PREDICTIONS/" 
finemap <- "SUSIE_finemapped_eQTLs_GTEx_v8_ISM_SNP-predict_ANNOTATED_11092025.txt"
control <- "SUSIE_control_pip0.01_eQTLs_GTEx_v8_ISM_SNP-predict_ANNOTATED_13102025.txt"
random <- "SUSIE_random_eQTLs_GTEx_v8_ISM_SNP-predict_ANNOTATED_13102025.txt"

## FUNCTIONS ##
# Function to summarize one dataset for one score column
summarize_dataset <- function(df, set_name, score_col) {
  df %>%
    group_by(tissue) %>%
    summarise(mean_abs = mean(abs(.data[[score_col]]), na.rm = TRUE),
              prop_0.1 = mean(abs(.data[[score_col]]) > 0.1, na.rm = TRUE),
              n_0.1 = sum(!is.na(.data[[score_col]]) & abs(.data[[score_col]]) > 0.1),
              .groups = "drop") %>%
    mutate(set = set_name, score_type = score_col)
}

# Function for "safe" t-test
safe_ttest <- function(x, y) {
  x <- x[!is.na(x)]
  y <- y[!is.na(y)]
  if (length(x) > 1 && length(y) > 1) {
    t.test(x, y)$p.value
  } else {
    NA_real_
  }
}

# Function for "safe" Fisher test
safe_fisher <- function(a_pos, a_tot, b_pos, b_tot) {
  if (a_tot > 0 && b_tot > 0) {
    tab <- matrix(c(a_pos, a_tot - a_pos, b_pos, b_tot - b_pos),
                  nrow = 2, byrow = TRUE)
    fisher.test(tab)$p.value
  } else {
    NA_real_
  }
}


## RUN FOR DIFFERENT FILES ##
# load data tables
fm <- fread(paste0(basepath, finemap))
ct <- fread(paste0(basepath, control))
rd <- fread(paste0(basepath, random))

# Add additional columns
add_cols <- function(parm) {
  parm <- parm %>%
    mutate(
      final_delta = ifelse(is.na(snp_prom_stranded_ALT_value), delta, snp_prom_stranded_ALT_value),
      abs_fdelta = abs(final_delta),
      fdelta_bin = cut(
        abs_fdelta,
        breaks = c(0, 0.1, 0.3, 0.5, Inf),
        labels = c("0-0.1", "0.1-0.3", "0.3-0.5", "above 0.5"),
        include.lowest = TRUE
      )
    )
  
  return(parm)
}

fm <- add_cols(fm)
ct <- add_cols(ct)
rd <- add_cols(rd)

# Define which score columns to analyze
score_cols <- c("final_delta")

# Summarize all eqtl sets ? prediction columns
summary_list <- expand.grid(
  set = c("fm", "ct", "rd"),
  score_col = score_cols,
  stringsAsFactors = FALSE) %>%
  pmap_dfr(function(set, score_col) {
    summarize_dataset(get(tolower(set)), set, score_col)
  })

summary_df <- bind_rows(summary_list)

comparison_df <- summary_df %>%
  pivot_wider(names_from = set, values_from = c(mean_abs, prop_0.1, n_0.1))


# statistical tests for each tissue ? prediction column
stats_df <- expand.grid(tissue = unique(summary_df$tissue),
                        score_type = score_cols,
                        stringsAsFactors = FALSE) %>%
  rowwise() %>%
  mutate(p_abs_fc = safe_ttest(abs(fm[[score_type]][fm$tissue == tissue]),
                               abs(ct[[score_type]][ct$tissue == tissue])),
         p_abs_fr = safe_ttest(abs(fm[[score_type]][fm$tissue == tissue]),
                               abs(rd[[score_type]][rd$tissue == tissue])),
         p_prop_fc = safe_fisher(sum(fm[[score_type]][fm$tissue == tissue] > 0.1, na.rm = TRUE),
                                 sum(fm$tissue == tissue),
                                 sum(ct[[score_type]][ct$tissue == tissue] > 0.1, na.rm = TRUE),
                                 sum(ct$tissue == tissue)),
         p_prop_fr = safe_fisher(sum(fm[[score_type]][fm$tissue == tissue] > 0.1, na.rm = TRUE),
                                 sum(fm$tissue == tissue),
                                 sum(rd[[score_type]][rd$tissue == tissue] > 0.1, na.rm = TRUE),
                                 sum(rd$tissue == tissue))) %>%
  ungroup()


# Merge summary metrics and stats
final_table <- comparison_df %>%
  left_join(select(stats_df, tissue, score_type, starts_with("p_")), by = c("tissue", "score_type")) %>%
  as.data.table()

# get counts
delta <- final_table[score_type == "final_delta"]

signif <- delta[p_prop_fr < 0.05 & prop_0.1_fm > prop_0.1_rd, ] # tissues where prop fm is significantly bigger than prop randomo
table(signif$score_type)

mean(delta$prop_0.1_fm) * 100 # mean prop of variants with a score > 0.X for finemap
mean(delta$prop_0.1_rd) * 100
mean(delta$prop_0.1_ct) * 100
