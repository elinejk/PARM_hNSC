library(data.table)
library(tidyverse)

#!/usr/bin/env Rscript
args = commandArgs(trailingOnly=TRUE)

### paths ###
m1_path <- args[1]
outfile <- args[2]

surepath <- "/DATA/usr/e.koornstra/resources/VF250210_measured_activity_hNPC.txt"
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


# remove duplicates
a <- unique(a)



### save file ###
fwrite(a, outfile, sep='\t', quote=F, row.names=F)




