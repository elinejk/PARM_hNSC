library(data.table)
library(dplyr)


# paths
ism <- fread("V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/03_promoter_mutagenesis/02_hNPC_TSS/ISM_nucleotides_delta0.5_EK250619.txt")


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


# Now apply the function
get_stats(ism, "all data")







