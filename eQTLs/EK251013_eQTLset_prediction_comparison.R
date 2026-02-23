library(dplyr)
library(tidyr)
library(purrr)

## PATHS ##
basepath <- "V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/07_eQTLs/GTEx_v8/" 
finemap <- "SUSIE_finemapped_eQTLs_GTEx_v8_ISM_SNP-predict_ANNOTATED_11092025.txt"
control <- "SUSIE_control_pip0.01_eQTLs_GTEx_v8_ISM_SNP-predict_ANNOTATED_13102025.txt"
random <- "SUSIE_random_eQTLs_GTEx_v8_ISM_SNP-predict_ANNOTATED_13102025.txt"

## FUNCTIONS ##
# Function to summarize one dataset for one score column
summarize_dataset <- function(df, set_name, score_col) {
  df %>%
    group_by(tissue) %>%
    summarise(mean_abs = mean(abs(.data[[score_col]]), na.rm = TRUE),
              prop_0.5 = mean(abs(.data[[score_col]]) > 0.5, na.rm = TRUE),
              n_0.5 = sum(!is.na(.data[[score_col]]) & abs(.data[[score_col]]) > 0.5),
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

# Function for auROC
auroc_manual <- function(data, score_col, class_col) {
  data <- as.data.frame(data)
  data$label <- tolower(data[[class_col]])
  
  # Keep only pathogenic and benign
  data <- data[data$label == "positive" |  data$label == "negative", ]
  data$binary <- ifelse(data$label == "positive", 1, 0)
  
  # Order by descending score and extract values
  data <- data[order(-data[[score_col]]), ]
  scores <- data[[score_col]]
  labels <- data$binary
  
  # Compute true positive and false positive rates
  TPR <- cumsum(labels == 1) / sum(labels == 1)
  FPR <- cumsum(labels == 0) / sum(labels == 0)
  
  # Add start (0,0)
  TPR <- c(0, TPR)
  FPR <- c(0, FPR)
  
  # Compute area using trapezoidal rule
  auc <- sum((FPR[-1] - FPR[-length(FPR)]) * (TPR[-1] + TPR[-length(TPR)]) / 2)
  return(list(auROC = auc, FPR = FPR, TPR = TPR))
}


## RUN FOR DIFFERENT FILES ##
# load data tables
fm <- fread(paste0(basepath, finemap))
ct <- fread(paste0(basepath, control))
rd <- fread(paste0(basepath, random))

# Define which score columns to analyze
score_cols <- c("delta", "snp_prom_stranded_ALT_value")

# Summarize all eqtl sets × prediction columns
summary_list <- expand.grid(
  set = c("fm", "ct", "rd"),
  score_col = score_cols,
  stringsAsFactors = FALSE) %>%
  pmap_dfr(function(set, score_col) {
    summarize_dataset(get(tolower(set)), set, score_col)
  })

summary_df <- bind_rows(summary_list)

comparison_df <- summary_df %>%
  pivot_wider(names_from = set, values_from = c(mean_abs, prop_0.5, n_0.5))


# statistical tests for each tissue × prediction column
stats_df <- expand.grid(tissue = unique(summary_df$tissue),
                        score_type = score_cols,
                        stringsAsFactors = FALSE) %>%
  rowwise() %>%
  mutate(p_abs_fc = safe_ttest(abs(fm[[score_type]][fm$tissue == tissue]),
                               abs(ct[[score_type]][ct$tissue == tissue])),
         p_abs_fr = safe_ttest(abs(fm[[score_type]][fm$tissue == tissue]),
                               abs(rd[[score_type]][rd$tissue == tissue])),
         p_prop_fc = safe_fisher(sum(fm[[score_type]][fm$tissue == tissue] > 0.5, na.rm = TRUE),
                                 sum(fm$tissue == tissue),
                                 sum(ct[[score_type]][ct$tissue == tissue] > 0.5, na.rm = TRUE),
                                 sum(ct$tissue == tissue)),
         p_prop_fr = safe_fisher(sum(fm[[score_type]][fm$tissue == tissue] > 0.5, na.rm = TRUE),
                                 sum(fm$tissue == tissue),
                                 sum(rd[[score_type]][rd$tissue == tissue] > 0.5, na.rm = TRUE),
                                 sum(rd$tissue == tissue))) %>%
  ungroup()


# Merge summary metrics and stats
final_table <- comparison_df %>%
  left_join(select(stats_df, tissue, score_type, starts_with("p_")), by = c("tissue", "score_type")) %>%
  as.data.table()

# get counts
delta <- final_table[score_type == "delta"]

signif <- delta[p_prop_fr < 0.05 & prop_0.5_fm > prop_0.5_rd, ] # tissues where prop fm is significantly bigger than prop randomo
table(signif$score_type)

mean(delta$prop_0.5_fm) * 100 # mean prop of variants with a score > 0.X for finemap
mean(delta$prop_0.5_rd) * 100
mean(delta$prop_0.5_ct) * 100

## auROC ##
# prepare files
cols <- c("coord_id", "tissue", "delta")

fm <- select(fm, all_of(cols))
fm$label <- "positive"

ct <- select(ct, all_of(cols))
ct$label <- "negative"

rd <- select(rd, all_of(cols))
rd$label <- "negative"

set1 <- rbind(fm, ct)
set1 <- set1 %>%
  mutate(abs_delta = abs(delta))
set1 <- unique(set1)

set2 <- rbind(fm, rd)
set2 <- set2 %>%
  mutate(abs_delta = abs(delta))
set2 <- unique(set2)

# determine the auROC
tissues <- unique(fm$tissue)

auroc <- data.table()

for (i in tissues) {
  sub1 <- set1[set1$tissue == i, ]
  sub2 <- set2[set2$tissue == i, ]
  
  var_res1 <- auroc_manual(sub1, score_col = "abs_delta", class_col = "label")
  var_res2 <- auroc_manual(sub2, score_col = "abs_delta", class_col = "label")
  
  a <- data.table(
    tissue = i,
    auroc_fm_ct = var_res1$auROC,
    auroc_fm_rd = var_res2$auROC
  )
  
  auroc <- rbind(a, auroc)
  
}



