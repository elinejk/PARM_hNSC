library(data.table)
library(dplyr)


# paths
ism <- fread("V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/03_promoter_mutagenesis/02_hNPC_TSS/ISM_nucleotides_delta0.5_ANNOTATED_EK250619.txt")


# write a function to get the summary information
get_stats <- function(x, y) {
  a <- x
  
  print(paste0("Getting summary information for: ", y))
  
  # Get promoter information
  prom <- a$filename %>% as.data.table()
  prom <- unique(prom)
  
  print(paste0("Number of unique promoters: ", nrow(prom)))

  # Get gene information
  genes <- a$promoter %>% as.data.table()
  genes <- unique(genes)
  
  print(paste0("Number of unique genes: ", nrow(genes)))
  
  # Get mutation information
  snps <- select(a, all_of(c("chr", "pos_corrected", "strand_converted_Ref")))
  snps <- unique(snps)
  
  print(paste0("Number of mutations (chr, pos_corrected, ref): ", nrow(snps)))

  snp <- select(a, all_of(c("chr", "pos_corrected", "strand_converted_Ref", "strand_converted_Alt")))
  snp <- unique(snp)
  
  print(paste0("Number of mutations (chr, pos_corrected, ref_converted, alt_converted): ", nrow(snp)))
  
  # Mutations per promoter and per gene
  print(paste0("Average number of mutations per promoter (chr, pos_corrected, ref_converted): ", nrow(snps)/nrow(prom)))
  print(paste0("Average number of mutations per gene (chr, pos_corrected, ref_converted): ", nrow(snps)/nrow(genes)))
  
  print(paste0("Average number of mutations per promoter (chr, pos_corrected, ref_converted, alt_converted): ", nrow(snp)/nrow(prom)))
  print(paste0("Average number of mutations per gene (chr, pos_corrected, ref_converted, alt_converted): ", nrow(snp)/nrow(genes)))

  
}


# Now apply the function for each set you want to test
# all files
get_stats(ism, "all data")



# clinvar
cv <- ism[!is.na(ism$cv_pos), ]
benign <- cv[cv$cv_clnsig == "Benign" | cv$cv_clnsig == "Benign/Likely_benign" | cv$cv_clnsig == "Likely_benign", ]
vus <- cv[cv$cv_clnsig == "Conflicting_classifications_of_pathogenicity" | cv$cv_clnsig == "Uncertain_significance", ]
patho <- cv[cv$cv_clnsig == "Likely_pathogenic" | cv$cv_clnsig == "Pathogenic" | cv$cv_clnsig == "Pathogenic/Likely_pathogenic", ]


get_stats(cv, "all clinvar")
get_stats(benign, "benign or likely benign")
get_stats(vus, "VUS or conflicting")
get_stats(patho, "pathogenic or likely pathogenic")


# sfari
sfari <- ism[!is.na(ism$sfari_score), ]
sfari1 <- sfari[sfari$sfari_score == "1", ]
sfari2 <- sfari[sfari$sfari_score == "2", ]
sfari3 <- sfari[sfari$sfari_score == "3", ]
sfariS <- sfari[sfari$sfari_syndromic == "1", ]

get_stats(sfari, "all SFARI")
get_stats(sfari1, "SFARI score 1")
get_stats(sfari2, "SFARI score 2")
get_stats(sfari3, "SFARI score 3")
get_stats(sfariS, "SFARI syndromic")


# ddg2p
dd <- ism[!ism$dd_disease == "", ]

get_stats(dd, "all DDG2P genes")


