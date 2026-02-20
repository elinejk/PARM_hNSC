library(dplyr)
library(tidyr)
library(data.table)
library(GenomicRanges)
library(rtracklayer)

## THE PHASTCONS PART CANNOT BE RUN ON WINDOWS!! ##

# path
prom_path <- "V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/01_input_files/Promoters/"

# Load promoters
promoters <- fread(paste0(prom_path, "LBM20250409_all_TSSs_m250_p50_sequence_for_Eline.txt"))



## CREATE FUNCTIONS ##
# Function for CpG ratio
calc_CpG_ratio <- function(seq) {
  seq <- toupper(seq)
  Gs <- str_count(seq, "G")
  Cs <- str_count(seq, "C")
  CpGs <- str_count(seq, "CG")
  len <- nchar(seq)
  expected <- (Gs * Cs) / len
  ratio <- ifelse(expected > 0, CpGs / expected, NA)
  return(ratio)
}

# function for tata box, around -30 upstream of TSS
# for m250p50 use 221 and 241, for m300p100 use 261 and 281
detect_TATA <- function(seq, start_pos = 261, end_pos = 281) {
  seq <- toupper(seq)
  sub_seq <- substr(seq, start_pos, end_pos)
  grepl("TATA[AT]A[AT]", sub_seq)
}


# function for chromHMM state assignment
chromHMM_map <- list(
  TSS_Promoter = c("1_TssA", "2_TssAFlnk", "3_TxFlnk", "10_TssBiv"),
  Repressor = c("8_ZNF/Rpts", "11_BivFlnk", "13_ReprPC", "14_ReprPCWk"),
  Enhancer = c("6_EnhG", "7_Enh", "12_EnhBiv"),
  Transcribed = c("4_Tx", "5_TxWk")
)

assign_chromHMM_region <- function(state_str) {
  states <- unlist(strsplit(state_str, ","))
  if (any(states %in% chromHMM_map$TSS_Promoter)) return("TSS_Promoter")
  if (any(states %in% chromHMM_map$Enhancer)) return("Enhancer")
  if (any(states %in% chromHMM_map$Repressor)) return("Repressor")
  if (any(states %in% chromHMM_map$Transcribed)) return("Transcribed")
  return("Other")
}



## ANNOTATE WITH GENE INFORMATION ##
# prepare gencode file
gencode <- readGFF("/DATA/usr/e.koornstra/resources/gencode.v19.annotation.gtf.gz")

gencode <- gencode %>%
  separate_wider_delim(cols = gene_id, delim = ".", names = c("ENS_GENE_ID", NA), too_many="drop", cols_remove = FALSE) %>%
  separate_wider_delim(cols = transcript_id, delim = ".", names = c("ENST_ID", NA), too_many="drop", cols_remove = FALSE)

gencode <- select(gencode, all_of(c("ENST_ID", "ENS_GENE_ID"))) %>% unique()


# prepare promoter file
promoters <- promoters %>%
  separate_wider_delim(cols = ENS_ID, delim = ".", names = c("ENST_ID", NA), too_many="drop", cols_remove = FALSE)


# merge and remove extra columns
promoters <- merge(promoters, gencode, by = "ENST_ID",  all.x = TRUE)

promoters <- select(promoters, -ENST_ID)


rm(gencode)




## GET TATA AND CPG INFORMATION ##
# perform function for each promoter
promoters_annotated <- promoters %>%
  mutate(
    CpG_count = str_count(sequence, "CG"),
    CpG_ratio = calc_CpG_ratio(sequence),
    TATA_box = detect_TATA(sequence)
  )



# Classification of CpG content
promoters_annotated <- promoters_annotated %>%
  mutate(
    GC_content = (str_count(sequence, "G") + str_count(sequence, "C")) / nchar(sequence),
    CpG_class = case_when(
      GC_content >= 0.5 & CpG_ratio >= 0.6 ~ "High-CpG",
      TRUE ~ "Low-CpG"
    )
  )




## ANNOTATE WITH EXPRESSION DATA ##
# CAGE for NPC
cage <- fread("V:/ddata/CELB/poot/Eline Koornstra/Resources/Annotations/FANTOM5/hg19.cage_peak_phase1and2combined_tpm.osc_NEURO.VF240227_all_tss_m300_p100.overlap.bed")

names(cage) <- c("chr", "start", "end", "CAGE_ID", "CAGE_mean_TPM_NPC", "strand", "GENE_ENST")
cage <- cage %>%
  separate_wider_delim(cols = GENE_ENST, delim = "_", names = c(NA, "ENS_ID"), too_many="drop", cols_remove = FALSE)
cage <- select(cage, all_of(c("CAGE_mean_TPM_NPC", "ENS_ID")))

cage_stat <- cage %>%
  group_by(ENS_ID) %>%
  summarize(CAGE_mean_TMP_NPCs = mean(CAGE_mean_TPM_NPC),
            CAGE_max_TMP_NPCs = max(CAGE_mean_TPM_NPC))

promoters_annotated <- merge(promoters_annotated, cage_stat, by="ENS_ID", all.x=TRUE) %>%
  unique()

rm(cage)



# BrainSpan RNA seq
rnaseq <- fread("V:/ddata/CELB/poot/Eline Koornstra/Resources/Annotations/BRAINSPAN/brainspan_gencodev10_RNAseq.txt")

promoters_annotated <- merge(promoters_annotated, rnaseq, by.x = c("promoter", "ENS_GENE_ID"), by.y = c("gene_symbol", "ensembl_gene_id"), 
                             all.x=TRUE) %>% unique()
rm(rnaseq)




# BrainSpan microarray
marray <- fread("V:/ddata/CELB/poot/Eline Koornstra/Resources/Annotations/BRAINSPAN/brainspan_microarray.txt")

promoters_annotated <- merge(promoters_annotated, marray, by.x = c("promoter", "ENS_GENE_ID"), by.y = c("gene_symbol", "ensembl_gene_id"), 
                             all.x=TRUE) %>% unique()

rm(marray)


## ANNOTATE WITH NPC CHROMHMM ##
# promoter ranges
promoter_gr <- GRanges(
  seqnames = promoters$chr,
  ranges = IRanges(start = promoters$start, end = promoters$end),
  strand = promoters$strand
)
names(promoter_gr) <- promoters$promoter

# load chromhmm data
chromhmm <- import("V:/ddata/CELB/poot/Eline Koornstra/Resources/Annotations/ROADMAP/E009_25_imputed12marks_dense.bed.gz")

# get overlaps
overlaps <- findOverlaps(promoter_gr, chromhmm)

# Annotations
promoters_annotated$chrom_state <- NA
promoters_annotated$has_overlap <- FALSE
promoters_annotated$chromHMM_region <- NA

promoters_annotated$chrom_state[queryHits(overlaps)] <- mcols(chromhmm)$name[subjectHits(overlaps)]
promoters_annotated$has_overlap[queryHits(overlaps)] <- TRUE


all_hits <- split(mcols(chromhmm)$name[subjectHits(overlaps)], queryHits(overlaps))
promoters_annotated$all_states <- NA
promoters_annotated$all_states[as.numeric(names(all_hits))] <- sapply(all_hits, function(x) paste(unique(x), collapse = ","))
promoters_annotated$chromHMM_region <- sapply(promoters_annotated$chrom_state, assign_chromHMM_region)


rm(chromhmm)



## ANNOTATE WITH CONSERVATION SCORES ##
# import phastcons scores
phastcons <- BigWigFile("V:/ddata/CELB/poot/Eline Koornstra/Resources/Annotations/phastCons/hg19.100way.phastCons.bw")
phast_gr <- import(phastcons, which = promoter_gr, format = "bigWig", as = "GRanges")

# calculate average score for each promoter
overlaps <- findOverlaps(promoter_gr, phast_gr)

score_list <- split(mcols(phast_gr)$score[subjectHits(overlaps)], queryHits(overlaps))

promoters_annotated$phastCons_avg <- NA
promoters_annotated$phastCons_max <- NA

promoters_annotated$phastCons_avg[as.numeric(names(score_list))] <- sapply(score_list, mean, na.rm = TRUE)
promoters_annotated$phastCons_max[as.numeric(names(score_list))] <- sapply(score_list, max, na.rm = TRUE)


# add high low scores
promoters_annotated$phastCons_category <- ifelse(promoters_annotated$phastCons_avg >= 0.5, "high", "low")  

rm(phastcons)
rm(phast_gr)



## ANNOTATE WITH ENHANCER INFORMATION ##
# abc scores
abc <- fread("V:/ddata/CELB/poot/Eline Koornstra/Resources/Annotations/Enhancer_Promoter_Interactions/EPI_NSC_State034_hg19_REFORMAT.txt")

abc <- select(abc, all_of(c("GeneSymbol", "ABC_score")))

abc_stat <- abc %>%
  group_by(GeneSymbol) %>%
  summarize(mean_ABC_score = mean(ABC_score),
            max_ABC_score = max(ABC_score))

abc_stat$ABC_bin <- case_when(
  abc_stat$max_ABC_score < 0.25 ~ "0 - 0.25",
  abc_stat$max_ABC_score >= 0.25 & abc_stat$max_ABC_score < 0.5 ~ "0.25 - 0.5",
  abc_stat$max_ABC_score >= 0.5 & abc_stat$max_ABC_score < 0.75 ~ "0.5 - 0.75",
  abc_stat$max_ABC_score >= 0.75 ~ "0.75 - 1",
)

promoters_annotated <- merge(promoters_annotated, abc_stat, by.x="promoter", by.y="GeneSymbol", all.x=TRUE) %>% unique()

rm(abc)


# Enhancer dependence and enhancer contact complexity
fantom <- fread("V:/ddata/CELB/poot/Eline Koornstra/Resources/Annotations/FANTOM5/FANTOM5_FOCS_interactions.txt")
fantom_summary <- fantom %>% 
  group_by(sym_id) %>%
  summarise(
    n_enhancers_fantom = n_distinct(enh_id),
    enhancer_dep_fantom = n_enhancers_fantom >= 2  # threshold
  ) %>%
  as.data.table()


promoters_annotated <- merge(promoters_annotated, fantom_summary, by.x="promoter", by.y="sym_id", all.x=TRUE) %>% unique()

rm(fantom)




## ANNOTATE WITH HPA DATA ##
hpa <- fread("V:/ddata/CELB/poot/Eline Koornstra/Resources/Annotations/HPA/proteinatlas.tsv")

cols <- c("Gene", "Protein class", "RNA tissue specificity", "RNA tissue distribution", "RNA tissue specific nTPM")
hpa <- select(hpa, all_of(cols))


promoters_annotated <- merge(promoters_annotated, hpa, by.x = "promoter", by.y = "Gene", all.x=TRUE) %>% unique()

rm(hpa)




## SAVE RESULTS ##
fwrite(promoters_annotated, paste0(prom_path, "Annotated_promoter_table.txt"), row.names = FALSE,
       quote = F, sep = '\t')

