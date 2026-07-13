library(data.table)
library(tidyverse)
library(ggpubr)
library(GGally)
library(ggplot2)

## SET UP THE FILES
# Set paths
outpath <- "V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/01_PARM/04_ANNOTATIONS/01_PROMOTERS/02_NOT_TRAINED/03_PLOTS/"
outname <- "EK260529_HIST2D-plot_promoter-test-set_1perc-qt_pseudocount_"
surepath <- "/DATA/usr/e.koornstra/resources/VF250210_measured_activity_hNPC.txt"
cagepath <- "/DATA/usr/e.koornstra/resources/CAGE_FANTOM5/hg19.cage_peak_phase1and2combined_tpm.osc_NEURO.VF240227_all_tss_m300_p100.overlap.bed"

# combine prediction results
m1 <- fread("V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/01_PARM/04_ANNOTATIONS/01_PROMOTERS/01_ALL/EK250217_hNPC-TSS-Enh_all_tss_m300_p100_processed_annotated.txt")
m2 <- fread(" V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/01_PARM/04_ANNOTATIONS/01_PROMOTERS/01_ALL/EK250217_hNPC-TSS_all_tss_m300_p100_processed_annotated.txt")

m2 <- select(m2, all_of(c("header", "prediction_hNPC-TSS")))
df <- merge(m1, m2, by = "header")


## PREPARE THE FILE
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
combi_plot <- function(dataset, measurement) {
  tssp <- ggplot(dataset, aes(x=hNPC_TSS, y=dataset[[measurement]])) +
    geom_point(alpha = 0.5, color = "#cab2d6") +
    geom_smooth(method = "lm", se=TRUE, color = "black") +
    stat_cor(aes(label = after_stat(r.label)), method = "pearson") +
    labs(x = "PARM promoter activity", y = measurement, title = "TSS model") +
    theme_bw() +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) 
  
  enhp <- ggplot(dataset, aes(x=hNPC_TSS_EnhA,  y=dataset[[measurement]])) +
    geom_point(alpha = 0.5, color = "#cab2d6") +
    geom_smooth(method = "lm", se=TRUE, color = "black") +
    stat_cor(aes(label = after_stat(r.label)), method = "pearson") +
    labs(x = "PARM promoter activity", y = measurement, title = "TSS Enh model") +
    theme_bw() +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) 
  
  cplot <- ggarrange(tssp, 
                         enhp + 
                           theme(axis.text.y = element_blank(),
                                 axis.ticks.y = element_blank(),
                                 axis.title.y = element_blank()),
                         nrow = 1)
  
  #ggsave(paste0(basepath, "02_test_set/plots/", outname, "combiplot_pseudocount_", title, ".pdf"), combip,
  #       width = 9, height = 9)
}

hist_plot <- function(dataset, measurement) {
  tssp <- ggplot(dataset, aes(x=hNPC_TSS, y=dataset[[measurement]])) +
    geom_bin2d(bins = 100) +
    geom_smooth(method = "lm", se=TRUE, color = "black") +
    stat_cor(aes(label = after_stat(r.label)), method = "pearson") +
    labs(x = "PARM promoter activity", y = measurement, title = "TSS model") +
    scale_fill_continuous(palette = "magma", transform = "log", breaks = c(0, 10, 100)) +
    theme_bw() +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) 
  
  enhp <- ggplot(dataset, aes(x=hNPC_TSS_EnhA, y=dataset[[measurement]])) +
    geom_bin2d(bins = 100) +
    geom_smooth(method = "lm", se=TRUE, color = "black") +
    stat_cor(aes(label = after_stat(r.label)), method = "pearson") +
    labs(x = "PARM promoter activity", y = measurement, title = "TSS Enh model") +
    scale_fill_continuous(palette = "magma", transform = "log", breaks = c(0, 10, 100)) +
    theme_bw() +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) 
  
  cplot <- ggarrange(tssp, 
                     enhp + 
                       theme(axis.text.y = element_blank(),
                             axis.ticks.y = element_blank(),
                             axis.title.y = element_blank()),
                     nrow = 1, common.legend = TRUE, legend = "right")
  
  cplot
  ggsave(paste0(outpath, outname, measurement, ".pdf"), cplot,
         width = 9, height = 5)
}




## APPLY THE FUNCTION TO YOUR FILES
combi_plot(df_tested, "SuRE_log2RPM")
combi_plot(df_tested, "CAGE_log2TPM_NPC")

hist_plot(df_tested, "SuRE_log2RPM")
hist_plot(df_tested, "CAGE_log2TPM_NPC")


ggplot(df_tested, aes(x=hNPC_TSS_EnhA, y=hNPC_TSS)) +
  geom_bin2d(bins = 100) +
  geom_smooth(method = "lm", se=TRUE, color = "black") +
  stat_cor(aes(label = after_stat(r.label)), method = "pearson") +
  labs(x = "TSS Enh model", y = "TSS model") +
  scale_fill_continuous(palette = "magma", transform = "log", breaks = c(0, 10, 100)) +
  theme_bw() +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())

ggplot(df_tested, aes(x=SuRE_log2RPM, y=CAGE_log2TPM_NPC)) +
  geom_bin2d(bins = 100) +
  geom_smooth(method = "lm", se=TRUE, color = "black") +
  stat_cor(aes(label = after_stat(r.label)), method = "pearson") +
  labs(x = "SuRE promoter activity", y = "CAGE promoter activity") +
  scale_fill_continuous(palette = "magma", transform = "log", breaks = c(0, 10, 100)) +
  theme_bw() +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())


