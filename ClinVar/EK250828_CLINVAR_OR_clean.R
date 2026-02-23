library(data.table)
library(tidyverse)
library(ggbreak)
library(ggpubr)

## FUNCTIONS ##
# clinical significance summary function
create_summary  <-  function(dt, bin_col) {
  dt_filtered <- dt[!is.na(get(bin_col))]
  dt_melted <- dt_filtered[, .(clnsig_clean, bin = as.character(.SD[[1]])), .SDcols = bin_col]
  
  result <- dt_melted[, .N, by = .(clnsig_clean, bin)][, total := sum(N), by = clnsig_clean
  ][
    , perc := round(100 * N / total, 2)
  ][
    , .(clnsig_clean, bin, count = N, perc)
  ]
  
  return(result[])
}

# function to calculate the odds ratios
compute_odds_ratios <- function(dt, dataset_label = "dataset1") {
  # Calculate the total number of variants within each bin
  totals <- dt[, .(total_count = sum(count)), by = .(clnsig_clean, bin_type)]
  dt <- merge(dt, totals, by = c("clnsig_clean", "bin_type"), suffixes = c("", "_total"))
  
  # Set clnsig clean as labels
  a_label <- "pathogenic|likely_pathogenic"
  b_label <- "benign|likely_benign"
  
  ab_data <- dt[clnsig_clean %in% c(a_label, b_label)]
  
  # Make wide format
  ab_wide <- dcast(
    ab_data,
    bin_type + bin ~ clnsig_clean,
    value.var = c("count", "total_count")
  )
  
  # Temporarily rename columns
  setnames(ab_wide,
           old = c(paste0("count_", a_label), paste0("count_", b_label),
                   paste0("total_count_", a_label), paste0("total_count_", b_label)),
           new = c("count_A", "count_B", "total_count_A", "total_count_B"))
  
  # Calculate the number of variants not in a bin
  ab_wide[, `:=`(
    A_not = total_count_A - count_A,
    B_not = total_count_B - count_B
  )]
  
  # calculate the OR
  ab_wide[, odds_ratio := (count_A / count_B) / (A_not / B_not)]
  
  # Add dataset label
  ab_wide[, dataset := dataset_label]
  
  # Return only needed columns
  return(ab_wide[, .(bin_type, bin, odds_ratio, dataset)])
}


## LOAD THE FILE ##
nc <- fread("V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/01_PARM/05_CLINVAR/02_ANNOTATIONS/CLINVAR_ISM_SNP-predict_motifbreakR-snp0.1_VEP_ANNOTATED_NONCODING_14102025.txt") %>% as.data.table()


#Add additional columns
nc$abs_snp_prom_stranded_ALT_value <- abs(nc$snp_prom_stranded_ALT_value)
nc$abs_delta <- abs(nc$delta)

nc$ISM_bin <- cut(nc$abs_snp_prom_stranded_ALT_value, breaks=c(0, 0.1, 0.3, 0.5, Inf),
                  labels=c("0-0.1", "0.1-0.3","0.3-0.5", "above 0.5"),
                  include.lowest = TRUE)
nc$delta_bin <- cut(nc$abs_delta, breaks=c(0, 0.1, 0.3, 0.5, Inf),
                    labels=c("0-0.1", "0.1-0.3","0.3-0.5", "above 0.5"),
                    include.lowest = TRUE)
bin_levels <- c("0-0.1", "0.1-0.3", "0.3-0.5", "above 0.5")



# clean up the pathogenicity column
setDT(nc)
setnames(nc, "[18]CLNSIG", "CLNSIG")
nc[,  clnsig_clean := {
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
}, by = seq_len(nrow(nc))]

setnames(nc, "CLNSIG", "[18]CLNSIG")


# Make it smaller
nc <- select(nc, all_of(c("coord_id", "abs_delta", "abs_snp_prom_stranded_ALT_value", "delta_bin", "ISM_bin", "clnsig_clean", "[18]CLNSIG",
                          "[27]MC", "vep_id", "vep_allele", "vep_gene", "vep_transcript", "vep_symbol", "vep_consequence", "is_coding")))
names(nc) <- c("coord_id", "abs_delta", "abs_ism", "delta_bin", "ISM_bin", "clnsig_clean", "clnsig", "mc", 
               "vep_id", "vep_allele", "vep_gene", "vep_transcript", "vep_symbol", "vep_consequence", "is_coding")


# only retain the promoter with the largest ism effect
nc[, ISM_bin := factor(ISM_bin, levels = bin_levels, ordered = TRUE)]
setorder(nc, coord_id, -ISM_bin)
nc_oneprom <- nc[!duplicated(coord_id)]



## GET THE SUMSTATS FOR THE FILE ###
ism_all <- create_summary(nc, "ISM_bin")
ism_all$bin_type <- "ISM"
v_all <- create_summary(nc, "delta_bin")
v_all$bin_type <- "variant"
summary_filtered <- bind_rows(ism_all, v_all)


rm(ism_all)
rm(v_all)


### ODDS RATIOS ###
# CALCULATE THE ODDS RATIOS
or_filtered <- compute_odds_ratios(summary_filtered, dataset_label = "non-coding")


# PLOT THE ODDS RATIOS
orplot <- ggplot(or_filtered, aes(x = bin, y = odds_ratio, fill = dataset)) +
  geom_bar(stat = "identity", position = position_dodge()) +
  scale_y_continuous(trans = "log10", breaks = c(0.1, 0.5, 1, 2.5, 5, 10, 20, 40, 60)) + 
  labs(
    x = "Absolute prediction score",
    y = "Odds Ratio (Pathogenic vs Benign)",
    fill = "Dataset"
  ) +
  facet_wrap(~bin_type, nrow= 1) +
  theme_bw(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.minor = element_blank())

ggsave("V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/06_clinvar/plots/EK251021_noncoding_Clinvar_OR_noduplicates.pdf",
       orplot, height = 5, width = 7)



# P-VALUES FOR THE OR BINS
data <- nc_oneprom
data$label <- tolower(data$clnsig_clean)
data <- data[grepl("pathogenic", data$label) | grepl("benign", data$label), ]

# variant delta
data$binary_him <- ifelse(data$abs_delta > 0.5, 1, 0)

tab <- table(data$clnsig_clean, data$binary_him)
print(tab)

fisher_result <- fisher.test(tab) # slow with large numbers
fisher_result

# ISM delta
data$binary_him <- ifelse(data$abs_ism > 0.5, 1, 0)

tab <- table(data$clnsig_clean, data$binary_him)
print(tab)

fisher_result <- fisher.test(tab) # slow with large numbers
fisher_result


