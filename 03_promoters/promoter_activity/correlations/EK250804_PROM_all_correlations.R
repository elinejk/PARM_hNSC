library(dplyr)
library(tidyr)
library(stringr)
library(data.table)
library(ggplot2)


## PREPARE PARM FILE ##
# combine results
m1 <- fread("V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/02_promoter_predictions/01_all_promoters/EK250217_hNPC-TSS-Enh_all_tss_m300_p100_processed.txt")
m2 <- fread("V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/02_promoter_predictions/01_all_promoters/EK250217_hNPC-TSS_all_tss_m300_p100_processed.txt")

m2 <- select(m2, all_of(c("header", "prediction_hNPC-TSS")))
parm <- merge(m1, m2, by = "header")

parm <- parm %>%
  separate_wider_delim(cols = header, delim = ":", names = c("FEAT_ENST", NA, NA, NA), too_many="drop", cols_remove = FALSE) %>%
  mutate(FEAT = paste0("0_", FEAT_ENST))


# filter on test set
testedset <- fread("V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/02_promoter_predictions/features_in_test.bed")

parm_tested <- parm[parm$FEAT %in% testedset$TSS, ]




## ANNOTATE PARM RESULTS ##
# with SuRE expression
sure <- fread("V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/VF250210_measured_activity_hNPC.txt")
sure <- sure[sure$FEATtype == "0", ]


parm_annot <- merge(parm_tested, sure, by = "FEAT", all.x=TRUE)



# with promoter annotations
annots <- fread("V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/01_input_files/Promoters/EK250915_all_TSSs_m300_p100_sequence_annotated.txt")

annots$FEAT <- paste0("0_", annots$promoter, "_", annots$ENS_ID)


parm_annot <- merge(parm_annot, annots, by = "FEAT", all.x = TRUE)






## SET VARIABLES ##
# The two columns to correlate against others
ref_cols <- c("prediction_hNPC-TSS", "prediction_hNPC-TSS-Enh")

# columns you want to correlate to
cor_cols <- c("bs_pcw_mean_rpkm","bs_moye_mean_rpkm", "bs_mean_RPKM_8pcw","bs_mean_RPKM_9pcw","bs_mean_RPKM_12pcw",
              "bs_mean_RPKM_13pcw","bs_mean_RPKM_16pcw","bs_mean_RPKM_17pcw","bs_mean_RPKM_19pcw","bs_mean_RPKM_21pcw",
              "bs_mean_RPKM_24pcw","bs_mean_RPKM_25pcw","bs_mean_RPKM_26pcw","bs_mean_RPKM_35pcw","bs_mean_RPKM_37pcw",
              "bs_mean_expr_all_pcw", "bs_mean_expr_all_moye", "bs_mean_expr_8pcw","bs_mean_expr_9pcw","bs_mean_expr_12pcw",
              "bs_mean_expr_13pcw", "bs_mean_expr_16pcw","bs_mean_expr_17pcw","bs_mean_expr_19pcw","bs_mean_expr_21pcw",
              "bs_mean_expr_24pcw", "bs_mean_expr_25pcw","bs_mean_expr_26pcw",
              "CAGE_mean_TMP_NPCs", "mean_Log2RPM_hNPC")



# variables you want to group by
group_vars <- list(
  enhancer_dep_fantom = unique(annots$enhancer_dep_fantom),
  CpG_class = unique(annots$CpG_class),
  TATA_box = unique(annots$TATA_box),
  chromHMM_region = unique(annots$chromHMM_region),
  phastCons_category = unique(annots$phastCons_category),
  ABC_bin = unique(annots$ABC_bin),
  `RNA tissue distribution` = unique(annots$`RNA tissue distribution`)
)

# Calculate pseudocounts for each y column (1% quantile of non-zero values)
pseudocounts <- list()

for (y in cor_cols) {
  if (y == "mean_Log2RPM_hNPC") {
    pseudocounts[[y]] <- NA  # Already log2-transformed
  } else {
    y_values <- parm_annot[[y]]
    y_nonzero <- y_values[y_values > 0 & is.finite(y_values)]
    if (length(y_nonzero) >= 1) {
      pseudocounts[[y]] <- quantile(y_nonzero, probs = 0.01, na.rm = TRUE)
    } else {
      pseudocounts[[y]] <- NA  # No non-zero values
    }
  }
}

# Print the pseudocount table
pseudocount_table <- data.frame(
  y_var = names(pseudocounts),
  pseudocount = unlist(pseudocounts),
  stringsAsFactors = FALSE
)

print(pseudocount_table)



# create a function for the correlations
compute_correlations <- function(subset_df, group_label, subgroup_label) {
  result_list <- list()
  
  # Skip empty group = promoters not fitting any category
  if (is.na(subgroup_label) || subgroup_label == "") return(NULL)
  
  for (x in ref_cols) {
    for (y in cor_cols) {
      if (x %in% names(subset_df) && y %in% names(subset_df)) {
        subdata <- subset_df %>%
          select(all_of(c(x, y))) %>%
          filter_all(all_vars(is.finite(.))) %>%
          drop_na()
        
        # Only calculate when there are at least ten promoters in a subgroup + add the pseudocount
        if (nrow(subdata) >= 10 && var(subdata[[x]]) != 0 && var(subdata[[y]]) != 0) {
          y_values <- subdata[[y]]
          
          if (y != "mean_Log2RPM_hNPC") {
            pseudo <- pseudocounts[[y]]
            # Avoid transforming if pseudocount is NA
            if (!is.na(pseudo) && pseudo > 0) {
              y_values <- log2(y_values + pseudo)
            } else {
              y_values <- NA  # Cannot compute with invalid pseudocount
            }
          }
          
          # Compute correlation only if y_values are valid
          if (all(is.finite(y_values)) && !all(is.na(y_values))) {
            cor_val <- cor(subdata[[x]], y_values, method = "pearson")
          } else {
            cor_val <- NA
          }
          
        } else {
          cor_val <- NA
        }
        
        result_list[[paste(x, y, sep = "_vs_")]] <- data.frame(
          group = group_label,
          subgroup = subgroup_label,
          x_var = x,
          y_var = y,
          n = nrow(subdata),
          correlation = cor_val,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  
  if (length(result_list) > 0) {
    return(do.call(rbind, result_list))
  } else {
    return(NULL)
  }
}


# Get the correlations
results <- list()

for (group_var in names(group_vars)) {
  for (level in group_vars[[group_var]]) {
    cat("Processing:", group_var, "=", level, "\n")
    subset_df <- parm_annot %>% filter(.data[[group_var]] == level)
    res <- compute_correlations(subset_df, group_label = group_var, subgroup_label = level)
    if (!is.null(res)) {
      results[[paste(group_var, level, sep = "_")]] <- res
    }
  }
}

# full dataset
nofilt_results <- compute_correlations(parm_annot, group_label = "All", subgroup_label = "All")
if (!is.null(nofilt_results)) {
  results[[length(results) + 1]] <- as.data.table(nofilt_results)
}

# combine the results
correlation_table <- rbindlist(results, use.names = TRUE, fill = TRUE)


## SAVE RESULTS ##
fwrite(correlation_table, 
       "V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/02_promoter_predictions/02_test_set/EK250915_hNPC_m300_p100_correlations_1perc-ci_pseudocount.txt", 
       sep= "\t", quote = F, row.names = F)



## CREATE HEATMAP PLOT ##
# create extra variable name for plot
cor_df <- as.data.table(correlation_table)
cor_df$subset <- paste0(cor_df$group, "_", cor_df$subgroup)

cor_df$y_var <- factor(cor_df$y_var, levels = cor_cols)

# tss model plot
tss <- cor_df[cor_df$x_var == "prediction_hNPC-TSS", ]

p <- ggplot(tss, aes(x = y_var, y = subset, fill = correlation)) +
  geom_tile(color = "black") +
  geom_text(aes(label = round(correlation, 2)), size = 3) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0,
                       na.value = "grey", name = "Correlation") +
  theme_minimal(base_size = 12) +
  labs(title = paste("Correlation Heatmap for TSS model"),
       x = "Correlation with", y = "Split on") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

p


# tss enh model plot
enh <- cor_df[cor_df$x_var == "prediction_hNPC-TSS-Enh", ]

pp <- ggplot(enh, aes(x = y_var, y = subset, fill = correlation)) +
  geom_tile(color = "black") +
  geom_text(aes(label = round(correlation, 2)), size = 3) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0,
                       na.value = "grey", name = "Correlation") +
  theme_minimal(base_size = 12) +
  labs(title = paste("Correlation Heatmap for TSS EnhA model"),
       x = "Correlation with", y = "Split on") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

pp
