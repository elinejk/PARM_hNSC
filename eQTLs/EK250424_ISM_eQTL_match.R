library(data.table)
library(dplyr)
library(tidyr)
library(stringr)
library(GenomicRanges)

# this script assumes you have already annotated the mutation files! For example after running the PARM SNP prediction pipeline

# PATHS #
inpath <- "/DATA/usr/e.koornstra/projects/PARM/04_ANNOTATIONS/02_SNPs/05_eQTLs/EK251013_SUSIE_random_eQTLs_GTEx_v8_hNPC_TSS_ANNOTATED.txt"
interpath <- "/DATA/usr/e.koornstra/projects/PARM/06_eQTLs/SUSIE_random_eQTLs_GTEx_v8_ISM_results_13102025.txt"
outpath <- "/DATA/usr/e.koornstra/projects/PARM/06_eQTLs/SUSIE_random_eQTLs_GTEx_v8_ISM_SNP-predict_ANNOTATED_13102025.txt"
root_folder <- "/DATA/usr/e.koornstra/projects/PARM/02_PARM_RESULTS/01_PROMOTERS/01_ALL_PROMOTERS/hNPC_TSS/02_ISM/LB20250306_ISM_results"

# READ IN THE FILE WITH MUTATIONS THAT YOU WANT TO ANALYZE #
muts <- fread(inpath) %>%
  as.data.table()


# add a column to facilitate merging for eQTLs
#muts <- muts %>%
#  separate(col = variant_id, into = c("chr", "pos", "ref", "alt", NA), sep = "_", remove = FALSE)

muts$coord_id <- paste0(muts$chromosome, ":", muts$end, ":", muts$allele1, ":", muts$allele2)


# ANNOTATE WITH GENCODE GENE INFORMATION
print("adding gene information")
gencode <- fread("/DATA/usr/e.koornstra/resources/Gencode/gencode.v19.annotation.genes.bed.gz")
gencode <- select(gencode, all_of(c("gene_id", "ens_id", "gene_type")))
gencode <- gencode %>% separate(col = ens_id, into = c("ens_id", NA), sep = "\\.", remove = TRUE)
names(gencode) <- c("gene_name", "ens_id", "gene_type")

muts <- muts %>% separate(col = gene, into = c("eGene", NA), sep = "\\.", remove = FALSE)

muts <- merge(muts, gencode, by.x = "eGene", by.y="ens_id", all.x=TRUE)

muts <- as.data.table(muts)



# add TFBS to this file for delta 0.1
#print("preparing the motifbreakr file")
#tfbs <- fread("/DATA/usr/e.koornstra/projects/PARM/06_eQTLs/Fibroblasts_significant_eQTLs_GTEx-v7_delta01_MOTIFBREAKR_EK250526.tsv")

#tfbs <- tfbs[tfbs$effect == "strong", ]

#tfbs <- select(tfbs, all_of(c("SNP_id", "geneSymbol", "motifPos", "alleleDiff", "alleleEffectSize")))

#names(tfbs) <- c("coord_id", "TFBS_HOCOMOCOv11", "motifPos", "alleleDiff", "alleleEffectSize")


#tfbs_collapsed <- tfbs %>% 
#  group_by(coord_id) %>% 
#  summarise(TFBS_HOCOMOCOv11 = paste(TFBS_HOCOMOCOv11, collapse = "|"),
#            motifPos = paste(motifPos, collapse = "|"),
#            alleleDiff = paste(alleleDiff, collapse = "|"),
#            alleleEffectSize = paste(alleleEffectSize, collapse = "|")) %>%
#  as.data.table()

#print("adding the motifbreakR data to the SNP file")
#muts <- merge(muts, tfbs_collapsed, by="coord_id", all.x=TRUE)

#muts <- unique(muts)



# NOW ADD THE INFORMATION FOR PARM MUTAGENESIS #
print("adding mutagenesis data")
# Function to complement nucleotides
complement_nt <- function(nt) {
  nt <- toupper(nt)
  fcase(
    nt == "A", "T",
    nt == "T", "A",
    nt == "C", "G",
    nt == "G", "C",
    default = nt
  )
}

# List all mutagenesis files recursively
files <- list.files(root_folder, pattern = "^mutagenesis_.*\\.txt\\.gz$", recursive = TRUE, full.names = TRUE)

# File to save results
results <- list()

# Start the loop through each mutagenesis file
for (f in files) {
  ism <- fread(f)
  
  ism$chr <- gsub("chr", "",  ism$chr)
  ism$pos_corrected <- ifelse(ism$strand == "+",  ism$pos + 1,  ism$pos)
  ism$original_promoter_pos <- ism$pos
  
  # Ensure strand is consistent
  strand_vals <- unique(ism$strand)
  if (length(strand_vals) != 1) {
    warning(paste("Skipping", f, "- inconsistent strand values"))
    next
  }
  strand <- strand_vals[1]
  
  # Prepare files for join
  muts$chr <- muts$chromosome
  muts[, chr := as.character(chr)]
  ism[, chr := as.character(chr)]
  
  # Join with variants on CHROM and POS
  muts$pos_corrected <- as.numeric(muts$end)
  muts$variant_pos <- as.numeric(muts$end)
  
  setkey(muts, chr, pos_corrected)
  setkey(ism, chr, pos_corrected)
  joined <- merge(muts, ism, by = c("chr", "pos_corrected"), all = FALSE)
  
  if (nrow(joined) == 0) next
  
  
  # Apply strand correction
  joined[, snp_prom_stranded_REF := ifelse(strand == "-", complement_nt(ref), ref)]
  joined[, snp_prom_stranded_ALT := ifelse(strand == "-", complement_nt(alt), alt)]
  
  joined$ref_match <- ifelse(joined$Ref == joined$snp_prom_stranded_REF, TRUE, FALSE)
  
  # Lookup ALT column value
  joined[, snp_prom_stranded_ALT_value := mapply(function(row, col) row[[col]], split(.SD, 1:nrow(.SD)), snp_prom_stranded_ALT),
         .SDcols = c("A", "C", "G", "T")]
  
  
  # Add metadata and change column names for ISM data
  joined[, `:=`(
    promoter = basename(f))]
  
  setnames(joined, old = c("Ref", "strand", "A", "C", "G", "T"), 
           new = c("promoter_Ref", "promoter_strand", "ISM_A", "ISM_C", "ISM_G", "ISM_T"))
  
  results[[length(results) + 1]] <- joined
  
  cat("Processed:", f, "\n")
  
  gc() # clear up memory
  
}

# combine output files and get relevant columns
final <- rbindlist(results, fill = TRUE) %>%
  as.data.table()
final <- select(final, all_of(c("coord_id", "promoter", "promoter_Ref", "original_promoter_pos", "pos_corrected", "promoter_strand", 
                                "ISM_A", "ISM_C", "ISM_G", "ISM_T", 
                                "snp_prom_stranded_REF", "snp_prom_stranded_ALT", "snp_prom_stranded_ALT_value")))


# convert NULL values to NA
final[] <- lapply(final, function(col) {
  if (is.list(col)) {
    lapply(col, function(x) if (is.null(x)) NA else x)
  } else {
    col
  }
})


# Save intermediate file
print("saving ISM results")
fwrite(final, interpath, sep='\t', quote = F, row.names=F)

#final <- fread(interpath) # for trouble shooting the merges, to prevent having to run the whole thing again


# Combine and merge with original file
print("combining ISM data with annotated SNP file")
final$snp_prom_stranded_ALT_value <- as.numeric(final$snp_prom_stranded_ALT_value)
final_muts <- merge(muts, final, by = "coord_id", all = TRUE, allow.cartesian=TRUE)

final_muts <- unique(final_muts)



# SAVE THE FILE #
print("saving the final file")
fwrite(final_muts, outpath, sep='\t', quote = F, row.names=F)







