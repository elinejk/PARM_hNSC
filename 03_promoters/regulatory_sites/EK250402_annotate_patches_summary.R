library(data.table)
library(tidyverse)


# paths
infile <- "/home/ekoornstra/parm/in_silico_mutagenesis/hNPC_TSS_ISM/EK250401_filtered_hits_all_promoters_hNPC_TSS.bed.gz"
outfile <- "/home/ekoornstra/parm/in_silico_mutagenesis/hNPC_TSS_ISM/EK250403_filtered_hits_all_promoters_hNPC_TSS_ANNOTATED.bed.gz"


### STEP 0: READ IN PATCHES FILE ###
cn <- fread(infile)


### STEP 1: ANNOTATE THE PATCHES WITH SFARI AND DDG2P ###
## SFARI GENES
print("preparing SFARI file")
# prepare file
sfari <- fread("/gpfs/home6/ekoornstra/resources/SFARI/SFARI-Gene_genes_01-13-2025release_03-24-2025export.csv")

cols <- c("gene-symbol", "ensembl-id", "gene-score", "syndromic")
sfari <- select(sfari, all_of(cols))

names(sfari) <- c("sfari_gene", "sfari_ensembl_id", "sfari_score", "sfari_syndromic")


# merge with critical nucleotides file
print("combining sfari and patches")
cn <- merge(cn, sfari, by.x="gene.id", by.y="sfari_gene", all.x = TRUE)





## DDG2P GENES
print("preparing DDG2P file")
# prepare file
dd <- fread("/gpfs/home6/ekoornstra/resources/DDG2P/G2P_DD_2025-03-24.csv")

cols <- c("gene symbol", "disease name", "allelic requirement", "molecular mechanism")
dd <- select(dd, all_of(cols))

names(dd) <- c("dd_gene", "dd_disease", "dd_inheritance", "dd_mc")


# collapse genes that are linked to multiple disorders
print("collapsing rows of DDG2P file")
dd <- dd %>%
          group_by(dd_gene) %>%
          mutate(dd_disease = paste(dd_disease, collapse="|"),
                  dd_inheritance = paste(dd_inheritance, collapse = "|"),
                  dd_mc = paste(dd_mc, collapse = "|"))


# merge with critical nucleotides file
print("combining ddg2p and critical nucleotides")
cn <- merge(cn, dd, by.x="gene.id", by.y="dd_gene", all.x = TRUE)





## SAVE FILE
print("removing duplicate rows")
cn <- unique(cn)


print(cn)


print("saving file")
fwrite(cn, outfile, sep='\t', quote=F, row.names=F)




### STEP 2: GET SUMMARY INFORMATION ON NUMBER OF PATCHES PER GENE ###
# write a function to get the summary information
get_stats <- function(x, y) {
  a <- x
  
  print(paste0("Getting summary information for: ", y))
  
  # Get promoter information
  prom <- a$promoter_id %>% as.data.table()
  prom <- unique(prom)
  
  print(paste0("Number of unique promoters: ", nrow(prom)))

  # Get gene information
  genes <- a$gene.id %>% as.data.table()
  genes <- unique(genes)
  
  print(paste0("Number of unique genes: ", nrow(genes)))
  
  # Get patches information  
  print(paste0("Number of patches: ", nrow(a)))
  
  # Patches per promoter and per gene
  p_counts <- table(a$promoter_id) %>% as.data.table()
  
  print(paste0("Average number of mutations per promoter: ", mean(p_counts$N)))
  print(paste0("With range (", min(p_counts$N), " - ", max(p_counts$N), ")"))
  
  
  g_counts <- table(a$gene.id) %>% as.data.table()
  
  print(paste0("Average number of patches per gene: ", mean(g_counts$N)))
  print(paste0("With range (", min(g_counts$N), " - ", max(g_counts$N), ")"))
  
  
  # Print row to split between runs
  print("-----------------------------------------------------------------")

}


# Now apply the function for each set you want to test
# all files
get_stats(cn, "all data")


# sfari
sfari <- cn[!is.na(cn$sfari_score), ]
sfari1 <- sfari[sfari$sfari_score == "1", ]
sfari2 <- sfari[sfari$sfari_score == "2", ]
sfari3 <- sfari[sfari$sfari_score == "3", ]
sfariS <- sfari[sfari$sfari_syndromic == "1", ]
nsfari <- cn[is.na(cn$sfari_score), ]

get_stats(sfari, "all SFARI")
get_stats(sfari1, "SFARI score 1")
get_stats(sfari2, "SFARI score 2")
get_stats(sfari3, "SFARI score 3")
get_stats(sfariS, "SFARI syndromic")
get_stats(nsfari, "NOT IN SFARI")


# ddg2p
dd <- cn[!is.na(cn$dd_disease), ]
ndd <- cn[is.na(cn$dd_disease), ]

get_stats(dd, "all DDG2P genes")
get_stats(ndd, "NOT A DDG2P GENE")



### STEP 3: GET INFORMATION ON THE TFBS IN EACH PATCH ###
# create a function to get the information
get_tfbs <- function(x, y) {
  a <- x
  
  print(paste0("Getting TFBS summary information for: ", y))
  
  # Get counts for the TFBS
  tfbs <- a$tf.id %>% as.data.table()
  tfbs <- unique(tfbs)
  
  print(paste0("Number of unique TFs: ", nrow(tfbs)))
  
  
  # TFs that occur most often
  tf <- table(a$tf.id) %>% as.data.table()
  tf <- tf[order(tf$N, decreasing = TRUE), ]
  
  print("10 TFs that occur most often: ")
  print(tf[1:10, ])

  
  # Print row to split between runs
  print("-----------------------------------------------------------------")

}



# Now apply the function for each set you want to test
# all files
get_tfbs(cn, "all data")


# sfari
get_tfbs(sfari, "all SFARI")
get_tfbs(sfari1, "SFARI score 1")
get_tfbs(sfari2, "SFARI score 2")
get_tfbs(sfari3, "SFARI score 3")
get_tfbs(sfariS, "SFARI syndromic")
get_tfbs(nsfari, "NOT IN SFARI")


# ddg2p
get_tfbs(dd, "all DDG2P genes")
get_tfbs(ndd, "NOT A DDG2P GENE")

