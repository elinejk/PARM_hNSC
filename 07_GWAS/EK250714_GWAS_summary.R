library(data.table)
library(tidyverse)

##LOAD THE FILE##
df <- fread("V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/01_PARM/07_GWAS/01_COMBINED_PREDICTIONS/IQ_candidate_ISM_SNP-predict_ANNOTATED_28102025.txt")

# Add additional columns
df <- df %>%
  mutate(
    final_delta = ifelse(is.na(snp_prom_stranded_ALT_value), delta, snp_prom_stranded_ALT_value),
    abs_fdelta = abs(final_delta),
    fdelta_bin = cut(abs_fdelta,
                     breaks = c(0, 0.1, 0.3, 0.5, Inf),
                     labels = c("0-0.1", "0.1-0.3", "0.3-0.5", "above 0.5"),
                     include.lowest = TRUE)
  )

# Get basic count
print(paste0("Total number of unique candidate SNPs: ",
             uniqueN(df$SNP_ID)))


## SPLIT THE PROMOTER COLUMN ##
df <- df %>% 
  separate(col = promoter, into = c(NA, "promoter_id", NA, NA, NA, NA), sep = "\\_", remove = FALSE)


##SUMMARY STATS FOR ABSOLUTE DELTA0.5##
#Subset the file and add concordance
d <- df[df$final_delta > 0.5 | df$final_delta < -0.5, ]


#Get the stats
print(paste0("Number of candidate SNPs with a delta > 0.5: ",
             uniqueN(d$SNP_ID)))

