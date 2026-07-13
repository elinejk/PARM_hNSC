library(data.table)
library(tidyverse)
library(ggplot2)


## LOAD THE FILE ##
nc <- fread("V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/01_PARM/05_CLINVAR/02_ANNOTATIONS/CLINVAR_ISM_SNP-predict_motifbreakR-snp0.1_VEP_ANNOTATED_NONCODING_14102025.txt") %>% 
  as.data.table()

#Add additional columns
nc$abs_snp_prom_stranded_ALT_value <- abs(nc$snp_prom_stranded_ALT_value)
nc$abs_delta <- abs(nc$delta)

nc$ISM_bin <- cut(nc$abs_snp_prom_stranded_ALT_value, breaks=c(0, 0.1, 0.3, 0.5, Inf),
                  labels=c("0-0.1", "0.1-0.3","0.3-0.5", "above 0.5"))
nc$delta_bin <- cut(nc$abs_delta, breaks=c(0, 0.1, 0.3, 0.5, Inf),
                    labels=c("0-0.1", "0.1-0.3","0.3-0.5", "above 0.5"))
bin_levels <- c("0-0.1", "0.1-0.3", "0.3-0.5", "above 0.5")

nc$final_delta <- ifelse(is.na(nc$snp_prom_stranded_ALT_value), nc$delta, nc$snp_prom_stranded_ALT_value)
nc$abs_fdelta <- abs(nc$final_delta)
nc$fdelta_bin <- cut(nc$abs_fdelta, breaks=c(0, 0.1, 0.3, 0.5, Inf),
                     labels=c("0-0.1", "0.1-0.3","0.3-0.5", "above 0.5"),
                     include.lowest = TRUE)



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


# make it smaller
nc <- select(nc, all_of(c("coord_id", "delta", "abs_delta", "snp_prom_stranded_ALT_value", "abs_snp_prom_stranded_ALT_value", "delta_bin", "ISM_bin", "clnsig_clean", 
                          "[18]CLNSIG", "[12]CLNDN", "[26]GENEINFO", "[27]MC", "vep_id", "vep_allele", "vep_gene", "vep_transcript", 
                          "vep_symbol", "vep_consequence", "is_coding", "final_delta", "abs_fdelta")))
names(nc) <- c("coord_id", "delta", "abs_delta", "ism", "abs_ism", "delta_bin", "ISM_bin", "clnsig_clean", "clnsig", "clinvar_diagnosis" , "geneinfo", "mc",  
               "vep_id", "vep_allele", "vep_gene", "vep_transcript", "vep_symbol", "vep_consequence", "is_coding",
               "final_delta", "abs_fdelta")


# only retain the promoter with the largest ism effect
nc[, ISM_bin := factor(ISM_bin, levels = bin_levels, ordered = TRUE)]
setorder(nc, coord_id, -ISM_bin)
nc_oneprom <- nc[!duplicated(coord_id)]

# split gene info column
nc_oneprom <- nc_oneprom %>%
  separate_longer_delim(geneinfo, delim = "|") %>%
  separate(geneinfo, into = c("cv_gene", NA), sep = "\\:", remove=TRUE) %>%
  as.data.table()

nc_oneprom <- unique(nc_oneprom)


## ANNOTATE THE FILE ##
annotpath <- "V:/ddata/CELB/poot/Eline Koornstra/Resources/Annotations/"

# gnomAD
loeuf <- fread(paste0(annotpath, "gnomAD/gnomAD_v4.1_LOEUF_pLI.txt"))
loeuf <- loeuf[ , -c("gene_id")]

# subset to only use those with a gene name in clinvar
gene <- nc_oneprom[nc_oneprom$cv_gene != ".", ]

# Merge with the original file
merged <- merge(gene, loeuf, by.x = "cv_gene", by.y = "gene", all.x = TRUE)
merged <- unique(merged)




### GET STATS ###
# Define pathogenicity categories
merged[, pathocat := fifelse(clnsig_clean %in% c("pathogenic|likely_pathogenic"), "pathogenic",
                         fifelse(clnsig_clean %in% c("benign|likely_benign"), "benign", NA_character_))]

# Keep only defined pathogenic/benign variants
merged_sub <- merged[!is.na(pathocat)]
merged_sub <- merged_sub[!is.na(gnomadv4.1_highConf_pLI)]

# most constrained score only
setorder(merged_sub, coord_id, -gnomadv4.1_highConf_pLI)
nc_hpli <- merged_sub[!duplicated(coord_id)]

# benign variants with abs_delta > 0.5, with pLI < 0.1
benign <- merged[merged$pathocat == "benign" & merged$abs_fdelta > 0.5, ]
uniqueN(benign$coord_id)

low_constraint <- nc_hpli[nc_hpli$abs_fdelta > 0.5 & nc_hpli$gnomadv4.1_highConf_pLI < 0.1 & nc_hpli$pathocat == "benign", ]
uniqueN(low_constraint$coord_id)
