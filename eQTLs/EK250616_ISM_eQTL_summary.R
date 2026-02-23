library(data.table)
library(tidyverse)

##LOAD THE FILE##
df <- fread("/DATA/usr/e.koornstra/projects/PARM/06_eQTLs/FrontalCortex_ISM_SNP-predict_motifbreakR-snp0.1_ANNOTATED_07072025.txt")

#Get basic count
print(paste0("Total number of unique eVariants: ",
             uniqueN(df$variant_id)))


## SPLIT THE PROMOTER COLUMN ##
df <- df %>% separate(col = promoter, into = c(NA, "promoter_id", NA, NA, NA, NA), sep = "\\_", remove = FALSE)


##SUMMARY STATS FOR ABSOLUTE DELTA0.5##
#Subset the file and add concordance
d <- df[df$delta > 0.5 | df$delta < -0.5, ]
d$concordance <- ifelse((d$delta > 0 & d$slope > 0) | (d$delta < 0 & d$slope < 0),
                        "conc", "disc")

#Create a separate datatable with concordant hits
conc <- d[d$concordance == "conc", ]

#Get the stats
print(paste0("Number of eVariants-eGene pairs with a delta > 0.5: ",
             nrow(d)))

print(paste0("Number of eVariants with a delta > 0.5: ",
             uniqueN(d$variant_id)))

print(paste0("Concordant eVariants: ",
             uniqueN(conc$variant_id)))



## SUMMARY STATS FOR ISM##
#Subset on promoters and add promoter match and concordance
prom <- df[df$PARM_m250p50_promoter == "1", ]
prom$snp_prom_stranded_ALT_value <- as.numeric(prom$snp_prom_stranded_ALT_value)
prom$promoter_match <- ifelse(prom$gene_name == prom$promoter_id, "1", "0")
prom$concordance <- ifelse((prom$snp_prom_stranded_ALT_value > 0 & prom$slope > 0) | 
                             (prom$snp_prom_stranded_ALT_value < 0 & prom$slope < 0),
                           "conc", "disc")

#Separate dts for the stats
ism <- prom[(prom$snp_prom_stranded_ALT_value > 0.1 | prom$snp_prom_stranded_ALT_value < -0.1)
            & !is.na(prom$snp_prom_stranded_ALT_value), ] #meeting the ISM cutoff
pm <- ism[ism$promoter_match == "1",] #promoter matches
pc <- pm[pm$concordance == "conc", ] #concordant hits

#Get the stats
print(paste0("Number of eVariants in a promoter: ", uniqueN(prom$variant_id)))

print(paste0("Number of eVariants-eGene pairs with an ISM delta > 0.1: ", nrow(ism)))

print(paste0("Number of eVariants with an ISM delta > 0.1: ", uniqueN(ism$variant_id)))

print(paste0("Number of eVariant-eGene pairs with ISM0.1 promoter matches: ", nrow(pm)))

print(paste0("Unique eVariant ISM0.1 matches: ", uniqueN(pm$variant_id)))

print(paste0("ISM0.1 promoter matches that are concordant: ", nrow(pc)))




# Compare the two methods
cor.test(ism$snp_prom_stranded_ALT_value, ism$delta, method = "pearson")
