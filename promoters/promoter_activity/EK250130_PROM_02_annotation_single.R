library(data.table)
library(tidyverse)

#!/usr/bin/env Rscript
args = commandArgs(trailingOnly=TRUE)

### paths ###
m1_path <- args[1]
outfile <- args[2]

surepath <- "/DATA/usr/e.koornstra/resources/VF250210_measured_activity_hNPC.txt"
groseq <- "/DATA/usr/e.koornstra/resources/NPC_GROseq/GSM4162860_GROseq_NPC1_exp1.VF240227_all_tss_m300_p100.overlap.bed" #created with EK2402225_promoter_groseq_intersect.sh
epipath <- "/DATA/usr/e.koornstra/resources/NSC_EPI/EPI_NSC_State034_hg19_REFORMAT.txt"
hpapath <- "/DATA/usr/e.koornstra/resources/HPA/proteinatlas.tsv"
cagepath <- "/DATA/usr/e.koornstra/resources/CAGE_FANTOM5/hg19.cage_peak_phase1and2combined_tpm.osc_NEURO.VF240227_all_tss_m300_p100.overlap.bed"


### read in reformatted parm results and merge them into one file ###
parm <- fread(m1_path)

parm <- parm %>%
  separate_wider_delim(cols = header, delim = ":", names = c("FEAT_ENST", NA, NA, NA), too_many="drop", cols_remove = FALSE)


### annotate with the measured sure activity ###
## THERE ARE MULTIPLE TRANSCRIPTS FOR SOME PROMOTERS SO YOU WILL GET SOME PROMOTERS LISTED MULTIPLE TIMES ##
# read and reformat file
sure <- fread(surepath)
sure <- sure[sure$FEATtype == "0", ]

sure <- sure %>%
  separate_wider_delim(cols = FEAT, delim = "_", names = c(NA, "FEATname", "FEATid"), too_many="drop", cols_remove = FALSE)

sure$FEAT_ENST <- paste0(sure$FEATname, "_", sure$FEATid)

# merge files
a <- merge(parm, sure, by="FEAT_ENST", all.x=TRUE)



#### annotate with groseq ###
# read and subset file
gro <- fread(groseq)
names(gro) <- c("chr", "start", "end", "TranscriptID", "RPM_NPC1_exp1", "strand", "FEAT_ENST")

gro_stat <- gro %>%
  group_by(FEAT_ENST) %>%
  summarize(mean_RPM_NPC_GROseq = mean(RPM_NPC1_exp1),
            max_RPM_NPC_GROseq = max(RPM_NPC1_exp1))

# merge files
a <- merge(a, gro_stat, by.x="FEAT_ENST", all.x=TRUE) %>%
  unique()


# merge files
a <- merge(a, gro_stat, by.x="Promoter", by.y="Gene", all.x=TRUE) %>%
  unique()



### annotate with cage ###
# read and subset file
cage <- fread(cagepath)
names(cage) <- c("chr", "start", "end", "CAGE_ID", "mean_TPM_NPC", "strand", "FEAT_ENST")

cage_stat <- cage %>%
  group_by(FEAT_ENST) %>%
  summarize(mean_TMP_NPCs = mean(mean_TPM_NPC),
            max_TMP_NPCs = max(mean_TPM_NPC))

# merge files
a <- merge(a, cage_stat, by.x="FEAT_ENST", all.x=TRUE) %>%
  unique()





### annotate with promoter enhancer interactions ###
# read and subset file
epi <- fread(epipath)
epi$enh_coords_hg19 <- paste0(epi$chr, ":", epi$start_hg19, "-", epi$end_hg19)
epi <- select(epi, all_of(c("GeneSymbol", "enh_coords_hg19", "ABC_score")))

epi_stat <- epi %>%
  group_by(GeneSymbol) %>%
  summarize(mean_ABC_score = mean(ABC_score),
            max_ABC_score = max(ABC_score),
            enh_coords_hg19 = paste(enh_coords_hg19, collapse = ";"), ABC_score = paste(ABC_score, collapse = ";"))


# merge files
a <- merge(a, epi_stat, by.x="Promoter", by.y="GeneSymbol", all.x=TRUE)



### annotation with human protein atlas ###
# read and subset file
hpa <- fread(hpapath)

cols <- c("Ensembl","Gene", "Protein class", "RNA tissue specificity", "RNA tissue distribution", "RNA tissue specific nTPM",
          "RNA single cell type specificity", "RNA single cell type distribution", "RNA single cell type specific nTPM")
hpa <- select(hpa, all_of(cols))


# merge files
a <- merge(a, hpa, by.x = "Promoter", by.y = "Gene", all.x=TRUE)

# remove duplicates
a <- unique(a)



### save file ###
fwrite(a, outfile, sep='\t', quote=F, row.names=F)




