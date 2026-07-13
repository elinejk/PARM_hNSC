library(data.table)
library(tidyverse)
library(ggpubr)
library(GGally)

## SET UP THE FILES
# Set paths
basepath <- "V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/02_promoter_predictions/"
fname <- "EK250224_hNPC_tss_m300_p100_processed_annotated.txt"

outname <- "EK250915_promoter-test-set_1perc-qt_pseudocount_"


# read the set of promoters and enhancers that were not used in the training of the model
testedset <- fread("V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/02_promoter_predictions/features_in_test.bed")



## PREPARE THE FILE
# merge results
df <- fread(paste0(basepath, "01_all_promoters/", fname))

cols <- c("Promoter", "FEAT", "prediction_hNPC-TSS", "prediction_hNPC-TSS-Enh", 
          "mean_Log2RPM_hNPC", "mean_TMP_NPCs")
df <- select(df, all_of(cols))


oldcols <- c("prediction_hNPC-TSS", "prediction_hNPC-TSS-Enh", "mean_Log2RPM_hNPC", "mean_TMP_NPCs")
newcols <- c("hNPC_TSS", "hNPC_TSS_EnhA", "SuRE_log2RPM", "CAGE_meanTPM_NPC")

setnames(df, old = oldcols, new = newcols)

# subset on tested files
df_tested <- df[df$FEAT %in% testedset$TSS, ]

# determine the pseudocount for CAGE
df_pseudo <- df_tested[!is.na(df_tested$CAGE_meanTPM_NPC) & df_tested$CAGE_meanTPM_NPC != "0", ]
pseudo <- quantile(df_pseudo$CAGE_meanTPM_NPC, probs = 0.01, na.rm=TRUE)
print(pseudo)


# calculate the log2 for the CAGE data
#df$CAGE_log2TPM_NPC <- log2(df$CAGE_meanTPM_NPC)
df_tested$CAGE_log2TPM_NPC <- log2(df_tested$CAGE_meanTPM_NPC + pseudo)



## CREATE A FUNCTION FOR PLOT ALL CORRELATIONS IN ONE PLOT
combi_plot <- function(dataset, title) {
  
  
  combip <- ggpairs(dataset, columns = plotcols, aes(alpha = 0.5),
                    upper = list(continuous = wrap("cor", method = "pearson")),
                    lower = list(continuous = wrap("smooth", size=0.5, colour="#cab2d6"))) +
    theme_bw() +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1),
          strip.text.x = element_text(size = 6.5),
          strip.text.y = element_text(size = 6.5))
  
  ggsave(paste0(basepath, "02_test_set/plots/", outname, "combiplot_pseudocount_", title, ".pdf"), combip,
         width = 9, height = 9)
  
  
}


## APPLY THE FUNCTION TO YOUR FILES
# indicate the columns you want to plot
plotcols <- c("hNPC_TSS", "hNPC_TSS_EnhA", 
              "SuRE_log2RPM", "CAGE_log2TPM_NPC")

combi_plot(df_tested, "CAGE")
#combi_plot(df_cut, "cage-mean3sd")


plotcols <- c("hNPC_TSS", "hNPC_TSS_EnhA", 
              "SuRE_log2RPM")

combi_plot(df_tested, "SURE")







## CREATE FUNCTION FOR THE SEPARATE PLOTS
make_plot <- function(fname, col1, col2, desc, d) {
  
  tmp <- fname[fname[[col2]] > d | fname[[col2]] < -d, ]
  
  p <- ggplot(tmp, aes(x=tmp[[col1]], y=tmp[[col2]], color = SuRE_status)) +
    geom_point(alpha = 0.5) +
    geom_smooth(method = "lm", se=FALSE) +
    stat_cor(aes(label = after_stat(r.label)), method = "pearson") +
    labs(x = col1, y = col2) +
    theme_bw() +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) +
    ggpubr::color_palette("jco")
  
  
  ggsave(paste0(basepath, "02_test_set/plots/", outname, desc, ".pdf"), p)
  
}



## RUN THE FUNCTION FOR YOUR COLUMNS
# run for the subset files
#make_plot(a, "log2_SuRE", "TSS_300bp", "TSS_300bp_delta0.1_all", 0.1)
#make_plot(a, "log2_SuRE", "TSS_300bp", "TSS_300bp_delta0.5_all", 0.5)
