library(data.table)
library(tidyverse)
library(ggpubr)
library(GGally)

## SET UP THE FILES
# Set paths
basepath <- "V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/02_promoter_predictions/"
fname <- "EK250224_hNPC_tss_m300_p100_processed_annotated.txt"
fname2 <- "EK250409_all_tss_m250_p50_sequences_processed_annotated.txt"

outname <- "EK250731_hNPC_tss_m300_p100_vs_m250_p50_promoter-activity_tested-set"


# read the set of promoters and enhancers that were not used in the training of the model
testedset <- fread("V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/02_promoter_predictions/features_in_test.bed")



## PREPARE THE FILE
# prepare file 1
df <- fread(paste0(basepath, "01_all_promoters/", fname))

cols <- c("Promoter", "FEAT_ENST", "header", "FEAT", "prediction_hNPC-TSS", "mean_Log2RPM_hNPC", "mean_TMP_NPCs")
df <- select(df, all_of(cols))


oldcols <- c("prediction_hNPC-TSS", "mean_Log2RPM_hNPC", "mean_TMP_NPCs")
newcols <- c("hNPC_TSS", "SuRE_log2RPM", "CAGE_meanTPM_NPC")

setnames(df, old = oldcols, new = newcols)


# prepare file 2
a <- fread(paste0(basepath, "01_all_promoters/", fname2))
cols <- c("promoter_id", "header", "prediction_hNPC-TSS")
a <- select(a, all_of(cols))

oldcols <- c("header", "prediction_hNPC-TSS")
newcols <- c("header_m250p50", "hNPC_TSS_m250p50")

setnames(a, old = oldcols, new = newcols)


coords <- fread("V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/01_input_files/promoters/LBM20250409_all_TSSs_m250_p50_sequence_for_Eline.txt")

coords$promoter_id <- paste0(coords$promoter, "_", coords$chr, "_", coords$start, "_", coords$end, "_strand", coords$strand)
coords$FEAT_ENST <- paste0(coords$promoter, "_", coords$ENS_ID)

coords <- select(coords, all_of(c("promoter_id", "FEAT_ENST")))

a <- merge(a, coords, by = "promoter_id", all.x=TRUE)


# merge the two files
df <- merge(df, a, by="FEAT_ENST")



## SUBSET ON TESTED 
df_tested <- df[df$FEAT %in% testedset$TSS, ]


## CREATE FUNCTION FOR THE SEPARATE PLOTS
make_plot <- function(dset, col1, col2) {

  p <- ggplot(dset, aes(x=dset[[col1]], y=dset[[col2]])) +
    geom_point(alpha = 0.5, color = "#CAB2D6") +
    geom_smooth(method = "lm", se=FALSE, color = "black") +
    stat_cor(aes(label = after_stat(r.label))) +
    labs(x = col1, y = col2) +
    theme_bw() +
    theme(panel.grid.major = element_blank(), 
          panel.grid.minor = element_blank())
  
  
  ggsave(paste0(basepath, "02_test_set/plots/", outname, ".pdf"), p)
  
}



## RUN THE FUNCTION FOR YOUR COLUMNS
# run for the subset files
make_plot(df_tested, "hNPC_TSS", "hNPC_TSS_m250p50")
