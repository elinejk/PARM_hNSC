library(data.table)
library(tidyverse)

args = commandArgs(trailingOnly=TRUE)

### paths ###
m1_path <- args[1] # TSS Enh model
m2_path <- args[2] # TSS model
outfile <- args[3]

surepath <- "/DATA/usr/e.koornstra/resources/VF250210_measured_activity_hNPC.txt"
cagepath <- "/DATA/usr/e.koornstra/resources/CAGE_FANTOM5/hg19.cage_peak_phase1and2combined_tpm.osc_NEURO.VF240227_all_tss_m300_p100.overlap.bed"


### read in reformatted parm results and merge them into one file ###
m1 <- fread(m1_path)
m2 <- fread(m2_path)

m2 <- select(m2, all_of(c("header", "prediction_hNPC-TSS")))
parm <- merge(m1, m2, by = "header")


parm <- parm %>%
  separate_wider_delim(cols = header, delim = ":", names = c("FEAT_ENST", NA, NA, NA), too_many="drop", cols_remove = FALSE)

#parm$FEATmerge <- paste0(parm$Promoter, "_", parm$Start, "_", parm$End)
#head(parm)


### add ensembl transcript ids ###
#enst <- fread("/DATA/usr/e.koornstra/projects/PARM/01_GET_FASTA/02_BED_FILES/LBM20250409_all_TSSs_m250_p50_sequence_for_Eline.txt")

#enst$promoter_id <- paste0(enst$promoter, "_", enst$chr, "_", 
#                           enst$start, "_", enst$end, "_strand", enst$strand)

#enst <- select(enst, all_of(c("promoter_id", "ENS_ID", "TSS_pos")))


#parm <- merge(parm, enst, by = "promoter_id", all.x = TRUE)


### annotate with the measured sure activity ###
# read and reformat file
sure <- fread(surepath)
sure <- sure[sure$FEATtype == "0", ]

sure <- sure %>%
  separate_wider_delim(cols = FEAT, delim = "_", names = c(NA, "FEATname", "FEATid"), too_many="drop", cols_remove = FALSE) %>%
  as.data.table()

sure$FEAT_ENST <- paste0(sure$FEATname, "_", sure$FEATid)

#sure$FEATmerge <- paste0(sure$FEATname, "_", sure$FEATstart, "_", sure$FEATend)
#head(sure)
#sure[sure$FEATmerge %like% "A1BG", ]

# merge files
a <- merge(parm, sure, by="FEAT_ENST", all.x=TRUE)
#head(a)



### annotate with cage ###
# read and subset file
cage <- fread(cagepath)
names(cage) <- c("chr", "start", "end", "CAGE_ID", "mean_TPM_NPC", "strand", "FEAT_ENST")

cage_stat <- cage %>%
  group_by(FEAT_ENST) %>%
  summarize(mean_TPM_NPCs = mean(mean_TPM_NPC),
            max_TPM_NPCs = max(mean_TPM_NPC))

# merge files
a <- merge(a, cage_stat, by ="FEAT_ENST", all.x=TRUE) %>%
  unique()




### save file ###
fwrite(a, outfile, sep='\t', quote=F, row.names=F)




