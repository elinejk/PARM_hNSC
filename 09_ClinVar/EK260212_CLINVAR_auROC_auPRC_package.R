library(data.table)
library(dplyr)
library(ggplot2)

## LOAD THE FILE ##
dt <- fread("/projects/0/AdamsLab/Projects/sure/deeplearning/results/ClinVar/CLINVAR_ISM_SNP-predict_motifbreakR-snp0.1_VEP_ANNOTATED_NONCODING_14102025.txt") %>% 
  as.data.table()


#Add additional columns
dt$abs_snp_prom_stranded_ALT_value <- abs(dt$snp_prom_stranded_ALT_value)
dt$abs_delta <- abs(dt$delta)

dt$ISM_bin <- cut(dt$abs_snp_prom_stranded_ALT_value, breaks=c(0, 0.1, 0.3, 0.5, Inf),
                  labels=c("0-0.1", "0.1-0.3","0.3-0.5", "above 0.5"))
dt$delta_bin <- cut(dt$abs_delta, breaks=c(0, 0.1, 0.3, 0.5, Inf),
                    labels=c("0-0.1", "0.1-0.3","0.3-0.5", "above 0.5"))
bin_levels <- c("0-0.1", "0.1-0.3", "0.3-0.5", "above 0.5")

dt$final_delta <- ifelse(is.na(dt$snp_prom_stranded_ALT_value), dt$delta, dt$snp_prom_stranded_ALT_value)
dt$abs_fdelta <- abs(dt$final_delta)
dt$fdelta_bin <- cut(dt$abs_fdelta, breaks=c(0, 0.1, 0.3, 0.5, Inf),
                     labels=c("0-0.1", "0.1-0.3","0.3-0.5", "above 0.5"),
                     include.lowest = TRUE)



# clean up the pathogenicity column
#setDT(dt)
#setnames(dt, "[18]CLNSIG", "CLNSIG")
#dt[,  clnsig_clean := {
#  clnsig_lower <- tolower(CLNSIG)
#  
#  is_conflicting <- grepl("conflicting_classifications_of_pathogenicity", clnsig_lower)
#  
#  has_pathogenic <- !is_conflicting & grepl("pathogenic", clnsig_lower)
#  has_likely_pathogenic <- !is_conflicting & grepl("likely_pathogenic", clnsig_lower)
#  has_benign <- grepl("benign", clnsig_lower)
#  has_likely_benign <- grepl("likely_benign", clnsig_lower)
#  has_vus <- grepl("uncertain_significance", clnsig_lower)
#  
#  is_pathogenic <- has_pathogenic | has_likely_pathogenic
#  is_benign <- has_benign | has_likely_benign
#  
#  if (sum(has_pathogenic, has_benign, has_vus) > 1) {
#    "conflicting_pathogenicity"
#  } else if (has_pathogenic) {
#    "pathogenic|likely_pathogenic"
#  } else if (has_benign) {
#    "benign|likely_benign"
#  } else if (has_vus) {
#    "VUS"
#  } else { 
#    "other"
#  }
#}, by = seq_len(nrow(dt))]
#
#setnames(dt, "CLNSIG", "[18]CLNSIG")


# backup dt and make it smaller
dt <- select(dt, all_of(c("coord_id", "abs_fdelta", "fdelta_bin", "abs_delta", "abs_snp_prom_stranded_ALT_value", "delta_bin", "ISM_bin", "clnsig_clean", "[18]CLNSIG",
                          "[27]MC", "vep_id", "vep_allele", "vep_gene", "vep_transcript", "vep_symbol", "vep_consequence", "is_coding")))
names(dt) <- c("coord_id", "abs_fdelta", "fdelta_bin", "abs_delta", "abs_ism", "delta_bin", "ISM_bin", "clnsig_clean", "clnsig", "mc", 
               "vep_id", "vep_allele", "vep_gene", "vep_transcript", "vep_symbol", "vep_consequence", "is_coding")


# only retain the promoter with the largest ism effect
dt[, ISM_bin := factor(ISM_bin, levels = bin_levels, ordered = TRUE)]
setorder(dt, coord_id, -ISM_bin)
dt_oneprom <- dt[!duplicated(coord_id)]



# pathogenic and benign only
nc <- dt_oneprom[
  clnsig_clean %in% c("pathogenic|likely_pathogenic",
                      "benign|likely_benign") &
    !is.na(abs_fdelta)
]
nc[, label := as.integer(clnsig_clean == "pathogenic|likely_pathogenic")]



### WITH PACKAGES ###
library(pROC)
library(PRROC)

## function
run_auc_analysis <- function(data, title_suffix = "") {
  
  # ROC
  roc_obj <- roc(response = data$label,
                 predictor = data$abs_fdelta,
                 quiet = TRUE,
                 direction = "auto")
  
  auc_roc <- auc(roc_obj)
  
  # PR curve
  pr_obj <- pr.curve(
    scores.class0 = data$abs_fdelta[data$label == 1],  # positives
    scores.class1 = data$abs_fdelta[data$label == 0],  # negatives
    curve = TRUE
  )
  
  auc_pr <- pr_obj$auc.integral
  
  cat("\n", title_suffix, "\n")
  cat("AUROC:", auc_roc, "\n")
  cat("AUPRC:", auc_pr, "\n")
  
  
  return(list(roc = roc_obj, pr = pr_obj,
              auc_roc = auc_roc,
              auc_pr = auc_pr))
}

## run
res_full <- run_auc_analysis(nc, "(Full dataset)")

dt_filtered <- nc[abs_fdelta > 0.5]
res_filtered <- run_auc_analysis(dt_filtered, "(abs_fdelta > 0.5)")


# Plot ROC
pdf("/projects/0/AdamsLab/Projects/sure/deeplearning/results/ClinVar/EK260325_auROC.pdf")
plot(res_full$roc, 
     type = "l", col = "#33A02C", lwd = 2,
     legacy.axes = TRUE,
     xlab = "False Positive Rate", ylab = "True Positive Rate",
     main = "Receiver Operating Curve")
lines(res_filtered$roc, 
      col = "#B2DF8A", lwd = 2,
      legacy.axes = TRUE,
      )
legend("bottomright", 
       legend = c(
         paste0("Full set (AUROC=", round(res_full$auc_roc, 2), ")"),
         paste0("delta > 0.5 (AUROC=", round(res_filtered$auc_roc, 2), ")")),
       col = c("#33A02C", "#B2DF8A"), 
       lwd = 2, 
       bty = "n")
dev.off()

# Plot PR
pdf("/projects/0/AdamsLab/Projects/sure/deeplearning/results/ClinVar/EK260325_auPRC.pdf")
plot(res_full$pr$curve[,1], res_full$pr$curve[,2],
     type = "l", col = "#33A02C", lwd = 2,
     xlab = "Recall", ylab = "Precision",
     main = "Precision-Recall Curve")
lines(res_filtered$pr$curve[,1], res_filtered$pr$curve[,2],
      col = "#B2DF8A", lwd = 2)
legend("topright",
       legend = c(
         paste0("Full set (AUPRC=", round(res_full$auc_pr, 2), ")"),
         paste0("delta > 0.5 (AUPRC=", round(res_filtered$auc_pr, 2), ")")),
       col = c("#33A02C", "#B2DF8A"),
       lwd = 2,
       bty = "n")
dev.off()
