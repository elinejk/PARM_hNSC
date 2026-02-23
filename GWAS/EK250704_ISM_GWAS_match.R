library(data.table)
library(dplyr)
library(tidyr)
library(stringr)
library(GenomicRanges)
library(BSgenome.Hsapiens.UCSC.hg19)

# this script assumes you have already annotated the mutation files! For example after running the PARM SNP prediction pipeline

# PATHS #
inpath <- "/DATA/usr/e.koornstra/projects/PARM/04_ANNOTATIONS/02_SNPs/04_GWAS/EK251028_GWAS_candidate_SCZ_hNPC_TSS_ANNOTATED.txt"
mbrpath <- ""

interpath <- "/DATA/usr/e.koornstra/projects/PARM/07_GWAS/SCZ_ISM_results_28102025.txt"
outpath <- "/DATA/usr/e.koornstra/projects/PARM/07_GWAS/SCZ_candidate_ISM_SNP-predict_ANNOTATED_28102025.txt"

root_folder <- "/DATA/usr/e.koornstra/projects/PARM/02_PARM_RESULTS/01_PROMOTERS/01_ALL_PROMOTERS/hNPC_TSS/02_ISM/LB20250306_ISM_results"




# READ IN THE FILE WITH MUTATIONS THAT YOU WANT TO ANALYZE #
muts <- fread(inpath)
muts <- unique(muts)

# get the reference allele for all snps
#genome <- BSgenome.Hsapiens.UCSC.hg19

#muts$chr <- paste0("chr", muts$chr)

#muts$ref <- mapply(function(chrom, position) {
#  as.character(getSeq(genome, chrom, position, position))
#}, muts$chr, muts$pos)

#muts <- muts %>%
#  mutate(alt = case_when(effect_allele == ref ~ non_effect_allele,
#                         non_effect_allele == ref ~ effect_allele,
#                         TRUE ~ NA_character_))

#muts <- muts %>%
#  mutate(mismatch_flag = ifelse(is.na(alt), TRUE, FALSE))

#muts$chr <- gsub("^chr", "", muts$chr)



## ADD TFBS
#print("preparing the motifbreakr file")
#tfbs <- fread(mbrpath)

#tfbs <- tfbs[tfbs$effect == "strong", ]

#tfbs <- select(tfbs, all_of(c("SNP_id", "geneSymbol", "motifPos", "alleleDiff", "effect")))

#names(tfbs) <- c("SNP_ID", "TFBS_HOCOMOCOv11", "motifPos", "alleleDiff", "effect")


#tfbs_collapsed <- tfbs %>% 
#  group_by(SNP_ID) %>% 
#  summarise(TFBS_HOCOMOCOv11 = paste(TFBS_HOCOMOCOv11, collapse = "|"),
#            motifPos = paste(motifPos, collapse = "|"),
#            alleleDiff = paste(alleleDiff, collapse = "|"),
#            alleleEffectSize = paste(effect, collapse = "|")) %>%
#  as.data.table()

#print("adding the motifbreakR data to the SNP file")
#muts <- merge(muts, tfbs_collapsed, by="SNP_ID", all.x=TRUE)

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
  muts[, chr := as.character(chr)]
  ism[, chr := as.character(chr)]
  
  # Join with variants on CHROM and POS
  muts$pos_corrected <- as.numeric(muts$pos)
  muts$variant_pos <- as.numeric(muts$pos)
  
  setkey(muts, chr, pos_corrected)
  setkey(ism, chr, pos_corrected)
  joined <- merge(muts, ism, by = c("chr", "pos_corrected"), all = FALSE)
  
  if (nrow(joined) == 0) next
  
  
  # Apply strand correction
  joined[, snp_prom_stranded_REF := ifelse(strand == "-", complement_nt(REF), REF)]
  joined[, snp_prom_stranded_ALT := ifelse(strand == "-", complement_nt(ALT), ALT)]
  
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

# Combine and merge with original file
final <- rbindlist(results, fill = TRUE)
final <- select(final, all_of(c("SNP_ID", "promoter", "promoter_Ref", "original_promoter_pos", "pos_corrected", "promoter_strand", 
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
final_muts <- merge(muts, final, by = "SNP_ID", all = TRUE)
final_muts <- unique(final_muts)



# SAVE THE FILE #
fwrite(final_muts, outpath, sep='\t', quote = F, row.names=F)







