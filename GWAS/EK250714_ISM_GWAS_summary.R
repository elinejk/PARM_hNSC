library(data.table)
library(tidyverse)

##LOAD THE FILE##
df <- fread("/DATA/usr/e.koornstra/projects/PARM/07_GWAS/SCZ_ISM_SNP-predict_motifbreakR_ANNOTATED_14072025.txt")

#Get basic count
print(paste0("Total number of unique candidate SNPs: ",
             uniqueN(df$SNP_ID)))


## SPLIT THE PROMOTER COLUMN ##
df <- df %>% separate(col = promoter, into = c(NA, "promoter_id", NA, NA, NA, NA), sep = "\\_", remove = FALSE)


##SUMMARY STATS FOR ABSOLUTE DELTA0.5##
#Subset the file and add concordance
d <- df[df$delta > 0.5 | df$delta < -0.5, ]


#Get the stats
print(paste0("Number of candidate SNPs with a delta > 0.5: ",
             uniqueN(d$SNP_ID)))


## SUMMARY STATS FOR ISM##
#Subset on promoters and add promoter match and concordance
prom <- df[df$PARM_m250p50_promoter == "1", ]
prom$snp_prom_stranded_ALT_value <- as.numeric(prom$snp_prom_stranded_ALT_value)


#Separate dts for the stats
ism <- prom[(prom$snp_prom_stranded_ALT_value > 0.1 | prom$snp_prom_stranded_ALT_value < -0.1)
            & !is.na(prom$snp_prom_stranded_ALT_value), ] #meeting the ISM cutoff

#Get the stats
print(paste0("Number of candidate SNPs in a promoter: ", uniqueN(prom$SNP_ID)))

print(paste0("Number of candidate SNPs with an ISM delta > 0.1: ", uniqueN(ism$SNP_ID)))



# Compare the two methods
cor.test(ism$snp_prom_stranded_ALT_value, ism$delta, method = "pearson")
