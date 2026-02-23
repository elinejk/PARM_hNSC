library(data.table)
library(tidyverse)
library(ggplot2)

## LOAD THE FILE ##
df <- fread("V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/06_clinvar/CLINVAR_ISM_SNP-predict_motifbreakR-snp0.1_VEP_ANNOTATED_14102025.txt") %>% 
  as.data.table()

# noncoding only
dt <- df[df$is_coding == 0, ]


#Add additional columns
dt$abs_snp_prom_stranded_ALT_value <- abs(dt$snp_prom_stranded_ALT_value)
dt$abs_delta <- abs(dt$delta)

dt$ISM_bin <- cut(dt$abs_snp_prom_stranded_ALT_value, breaks=c(0, 0.1, 0.3, 0.5, Inf),
                  labels=c("0-0.1", "0.1-0.3","0.3-0.5", "above 0.5"))
dt$delta_bin <- cut(dt$abs_delta, breaks=c(0, 0.1, 0.3, 0.5, Inf),
                    labels=c("0-0.1", "0.1-0.3","0.3-0.5", "above 0.5"))
bin_levels <- c("0-0.1", "0.1-0.3", "0.3-0.5", "above 0.5")



# clean up the pathogenicity column
setDT(dt)
setnames(dt, "[18]CLNSIG", "CLNSIG")
dt[,  clnsig_clean := {
  clnsig_lower <- tolower(CLNSIG)
  
  is_conflicting <- grepl("conflicting_classifications_of_pathogenicity", clnsig_lower)
  
  has_pathogenic <- !is_conflicting & grepl("pathogenic", clnsig_lower)
  has_likely_pathogenic <- !is_conflicting & grepl("likely_pathogenic", clnsig_lower)
  has_benign <- grepl("benign", clnsig_lower)
  has_likely_benign <- grepl("likely_benign", clnsig_lower)
  has_vus <- grepl("uncertain_significance", clnsig_lower)
  
  is_pathogenic <- has_pathogenic | has_likely_pathogenic
  is_benign <- has_benign | has_likely_benign
  
  if (sum(has_pathogenic, has_benign, has_vus) > 1) {
    "conflicting_pathogenicity"
  } else if (has_pathogenic) {
    "pathogenic|likely_pathogenic"
  } else if (has_benign) {
    "benign|likely_benign"
  } else if (has_vus) {
    "VUS"
  } else { 
    "other"
  }
}, by = seq_len(nrow(dt))]

setnames(dt, "CLNSIG", "[18]CLNSIG")


# backup dt and make it smaller
dt <- select(dt, all_of(c("coord_id", "abs_delta", "abs_snp_prom_stranded_ALT_value", "delta_bin", "ISM_bin", "clnsig_clean", "[18]CLNSIG",
                          "[27]MC", "vep_id", "vep_allele", "vep_gene", "vep_transcript", "vep_symbol", "vep_consequence", "is_coding")))
names(dt) <- c("coord_id", "abs_delta", "abs_ism", "delta_bin", "ISM_bin", "clnsig_clean", "clnsig", "mc", 
               "vep_id", "vep_allele", "vep_gene", "vep_transcript", "vep_symbol", "vep_consequence", "is_coding")


# only retain the promoter with the largest ism effect
dt[, ISM_bin := factor(ISM_bin, levels = bin_levels, ordered = TRUE)]
setorder(dt, coord_id, -ISM_bin)
dt_oneprom <- dt[!duplicated(coord_id)]



# pathogenic and benign only
nc <- dt_oneprom[
  clnsig_clean %in% c("pathogenic|likely_pathogenic",
                      "benign|likely_benign") &
    !is.na(abs_delta)
]
nc[, label := as.integer(clnsig_clean == "pathogenic|likely_pathogenic")]




### CUSTOM SCRIPT ###
custom_auc_analysis <- function(data, title_suffix = "") {
  
  # Order by decreasing score
  #data <- data[order(-abs_delta)]
  
  P <- sum(data$label == 1)
  N <- sum(data$label == 0)
  
  thresholds <- unique(data$abs_delta)
  
  TPR <- numeric(length(thresholds))
  FPR <- numeric(length(thresholds))
  Precision <- numeric(length(thresholds))
  Recall <- numeric(length(thresholds))
  
  for (i in seq_along(thresholds)) {
    t <- thresholds[i]
    
    pred <- ifelse(data$abs_delta >= t, 1, 0)
    
    TP <- sum(pred == 1 & data$label == 1)
    FP <- sum(pred == 1 & data$label == 0)
    FN <- sum(pred == 0 & data$label == 1)
    TN <- sum(pred == 0 & data$label == 0)
    
    TPR[i] <- TP / P
    FPR[i] <- FP / N
    Recall[i] <- TPR[i]
    Precision[i] <- ifelse((TP + FP) == 0, 1, TP / (TP + FP))
  }
  
  # ---- AUROC (trapezoidal rule) ----
  roc_df <- data.frame(FPR, TPR)
  roc_df <- roc_df[order(roc_df$FPR), ]
  auc_roc <- sum(diff(roc_df$FPR) *
                   (head(roc_df$TPR, -1) + tail(roc_df$TPR, -1)) / 2)
  
  # ---- AUPRC ----
  pr_df <- data.frame(Recall, Precision)
  pr_df <- pr_df[order(pr_df$Recall), ]
  auc_pr <- sum(diff(pr_df$Recall) *
                  (head(pr_df$Precision, -1) + tail(pr_df$Precision, -1)) / 2)
  
  cat("\n", title_suffix, "\n")
  cat("Custom AUROC:", auc_roc, "\n")
  cat("Custom AUPRC:", auc_pr, "\n")
  
  # ---- Plot ROC ----
  plot(roc_df$FPR, roc_df$TPR, type = "l", col = "red",
       xlab = "False Positive Rate",
       ylab = "True Positive Rate",
       main = paste("Custom ROC", title_suffix))
  abline(0,1,lty=2)
  
  # ---- Plot PR ----
  plot(pr_df$Recall, pr_df$Precision, type = "l", col = "darkgreen",
       xlab = "Recall",
       ylab = "Precision",
       main = paste("Custom PR", title_suffix))
  
  return(list(auc_roc = auc_roc, auc_pr = auc_pr))
}

## run
custom_full <- custom_auc_analysis(nc, "(Full dataset)")
custom_filtered <- custom_auc_analysis(
  nc[abs_delta > 0.1],
  "(abs_delta > 0.1)"
)


### WITH PACKAGES ###
library(pROC)
library(PRROC)

## function
run_auc_analysis <- function(data, title_suffix = "") {
  
  # ROC
  roc_obj <- roc(response = data$label,
                 predictor = data$abs_delta,
                 quiet = TRUE,
                 direction = "auto")
  
  auc_roc <- auc(roc_obj)
  
  # PR curve
  pr_obj <- pr.curve(
    scores.class0 = data$abs_delta[data$label == 1],  # positives
    scores.class1 = data$abs_delta[data$label == 0],  # negatives
    curve = TRUE
  )
  
  auc_pr <- pr_obj$auc.integral
  
  cat("\n", title_suffix, "\n")
  cat("AUROC:", auc_roc, "\n")
  cat("AUPRC:", auc_pr, "\n")
  
  # ---- Plot ROC ----
  plot(roc_obj, col = "blue", main = paste("ROC Curve", title_suffix))
  legend("bottomright", legend = paste("AUROC =", round(auc_roc, 3)))
  
  # ---- Plot PR ----
  plot(pr_obj, main = paste("PR Curve", title_suffix))
  legend("bottomleft", legend = paste("AUPRC =", round(auc_pr, 3)))
  
  return(list(roc = roc_obj, pr = pr_obj,
              auc_roc = auc_roc,
              auc_pr = auc_pr))
}

## run
res_full <- run_auc_analysis(nc, "(Full dataset)")

dt_filtered <- nc[abs_delta > 0.1]
res_filtered <- run_auc_analysis(dt_filtered, "(abs_delta > 0.1)")


