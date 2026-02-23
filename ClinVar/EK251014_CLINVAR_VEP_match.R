library(data.table)
library(dplyr)

# Read in clinvar file
cv <- fread("/DATA/usr/e.koornstra/projects/PARM/05_CLINVAR/CLINVAR_ISM_SNP-predict_motifbreakR-snp0.1_ANNOTATED_14102025.txt")

# Read in VEP files
vep_files <- list.files(path="/DATA/usr/e.koornstra/projects/PARM/VEP/",
                        pattern = "clinvar_chr*", full.names = TRUE)

vcf <- data.table()

for (i in seq_along(vep_files)) {
  # read in file and subset
  a <- fread(vep_files[i])
  a <- select(a, c("#Uploaded_variation", "Allele", "Gene", "Feature", "Consequence"))
  
  # combine into one datatable
  vcf <- rbind(vcf, a)
}

vcf <- unique(vcf)
fwrite(vcf, "/DATA/usr/e.koornstra/projects/PARM/VEP/clinvar_allchr_vep_annotated_reduced_14102025.txt", quote=F, row.names=F, sep='\t')

# Annotate VEP file with gene symbols
gc <- fread("/DATA/usr/e.koornstra/resources/Gencode/gencode.v19.annotation.genes.bed.gz")
gc <- select(gc, c("ens_id", "gene_id"))
gc <- separate(gc, col = ens_id, into = c("Gene", NA), sep = "\\.", remove = TRUE)
names(gc) <- c("Gene", "Symbol")

vcf <- merge(vcf, gc, by = "Gene", all.x = TRUE)
names(vcf) <- c("vep_gene", "vep_id", "vep_allele", "vep_transcript", "vep_consequence", "vep_symbol")
vcf <- unique(vcf)

# Identify coding variants
coding_terms <- c("transcript_ablation", "splice_acceptor_variant", "splice_donor_variant", "stop_gained", "frameshift_variant",
                  "stop_lost", "start_lost", "transcript_amplification", "feature_elongation", "feature_truncation",
                  "inframe_insertion", "inframe_deletion", "missense_variant", "protein_altering_variant", "splice_donor_5th_base_variant",
                  "splice_region_variant", "splice_donor_region_variant", "splice_polypyrimidine_tract_variant", 
                  "incomplete_terminal_codon_variant", "start_retained_variant", "stop_retained_variant", "synonymous_variant",
                  "coding_sequence_variant", "coding_transcript_variant", "NMD_transcript_variant")

vcf_long <- vcf[, .(vep_consequence = unlist(strsplit(vep_consequence, ","))), by = .(vep_id)]
vcf_long <- unique(vcf_long)
vcf_long[, is_coding := vep_consequence %in% coding_terms]
all_coding <- vcf_long[, .(all_coding = any(is_coding)), by = vep_id][all_coding == TRUE, vep_id] # cant have any coding
#all_coding <- vcf_long[, .(all_coding = all(is_coding)), by = vep_id][all_coding == TRUE, vep_id] # combination of coding and noncoding

rm(vcf_long)

# Collapse
vcf <- vcf %>%
  group_by(vep_id, vep_allele) %>%
  summarize(vep_gene = paste(vep_gene, collapse = "|"),
            vep_transcript = paste(vep_transcript, collapse = "|"),
            vep_symbol = paste(vep_symbol, collapse = "|"),
            vep_consequence = paste(vep_consequence, collapse = "|"))

# Add coding versus non coding column
vcf$is_coding <- ifelse(vcf$vep_id %in% all_coding, "1", "0")

# Combine VEP file with ClinVar
cv_vep <- merge(cv, vcf, by = "vep_id", all.x = TRUE)



# save
fwrite(cv_vep, "/DATA/usr/e.koornstra/projects/PARM/05_CLINVAR/CLINVAR_ISM_SNP-predict_motifbreakR-snp0.1_VEP_ANNOTATED_14102025.txt",
       sep = '\t', quote = F, row.names = F)




