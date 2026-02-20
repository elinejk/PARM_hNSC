library(data.table)
library(tidyverse)
library(psych)

args = commandArgs(trailingOnly=TRUE)

# for all of them make a facet grid using the hpa RNA tissue distribution
# generally need a dotplot for groseq vs sure
# need a plot to show three values: measured, groseq, max ABC score, color based on RNA tissue distribution

### paths ###
parm_results <- args[1]
outpath <- args[2]
dag <- args[3]
model <- args[4]

# read the set of promoters and enhancers that were not used in the training of the model
testedset <- fread("/DATA/usr/v.franceschini/PROJECTS/SURE_CNN/SuRE-CNN-Preprocessing-Pipeline-FOLDS/features_in_folds/tss_selection_m300_p100_stranded_EnhA_intersection/features_in_test.bed")




### CREATE A FUNCTION FOR THE MODEL COMPARISONS
# x is the dataframe, y is an identifier for the plot
f1 <- function(x, y) {
  if (model == "TSS_old") {
    parm_sub <- select(x, all_of(c("header", "prediction_hNPC-TSS-old", "mean_Log2RPM_hNPC")))
    figcol <- c("prediction_hNPC-TSS-old", "mean_Log2RPM_hNPC")
    
  } else if (model == "TSS") {
    parm_sub <- select(x, all_of(c("header", "prediction_hNPC-TSS", "mean_Log2RPM_hNPC")))
    figcol <- c("prediction_hNPC-TSS", "mean_Log2RPM_hNPC")
    
  } else if (model == "Enh"){
    parm_sub <- select(x, all_of(c("header", "prediction_hNPC-TSS-Enh", "mean_Log2RPM_hNPC")))
    figcol <- c("prediction_hNPC-TSS-Enh", "mean_Log2RPM_hNPC")
    
  }

  parm_sub <- unique(parm_sub)
  
  parm_sub <- parm_sub[!is.na(parm_sub$mean_Log2RPM_hNPC), ]
  parm_sub <- parm_sub[!parm_sub$mean_Log2RPM_hNPC == "Inf", ]
  parm_sub <- parm_sub[!parm_sub$mean_Log2RPM_hNPC == "-Inf", ]
  

  
  pdf(file=paste0(outpath, y , "_", model, "_plots_", dag, ".pdf"))
  
  pairs.panels(parm_sub[,..figcol], 
               method = "pearson", # correlation method
               hist.col = "#00AFBB",
               density = TRUE,  # show density plots
               ellipses = FALSE, # show correlation ellipses
               lm = TRUE, # should the correlation be a straight line
               pch = 20,
               #alpha = 0.5,
               rug = FALSE,
               #smoother = TRUE,
               #bg = c("#00AFBB", "#E7B800", "#FC4E07", "green4")[df$conc_int], # to change the colors needs pch 21
               main=paste0("Correlations between models and SuRE, ", y)
  )
  
  pairs.panels(parm_sub[,..figcol], 
               method = "pearson", # correlation method
               hist.col = "#00AFBB",
               density = TRUE,  # show density plots
               ellipses = FALSE, # show correlation ellipses
               lm = TRUE, # should the correlation be a straight line
               pch = 20,
               #alpha = 0.5,
               rug = FALSE,
               smoother = TRUE,
               #bg = c("#00AFBB", "#E7B800", "#FC4E07", "green4")[df$conc_int], # to change the colors needs pch 21
               main=paste0("Correlations between models and SuRE, ", y)
  )
  
  dev.off()
}



### CREATE A FUNCTION FOR THE COMPARISONS WITH GROSEQ AND ABC
f2 <- function(x, y){
  # first filter so you are not getting errors about missing values
  df <- x
  
  #df$log2RPM_NPC_GROseq <- log2(df$mean_RPM_NPC_GROseq)
  #df <- df[!df$log2RPM_NPC_GROseq == "-Inf",]
  
  df$log2TPM_NPC_CAGE <- log2(df$mean_TMP_NPCs)
  df <- df[!df$log2TPM_NPC_CAGE == "-Inf",]
  
  # now create the plot
  if (model == "TSS_old") {
    #figcol <- c("prediction_hNPC-TSS-old", "mean_Log2RPM_hNPC", "log2RPM_NPC_GROseq", "log2TPM_NPC_CAGE")
    figcol <- c("prediction_hNPC-TSS-old", "mean_Log2RPM_hNPC", "log2TPM_NPC_CAGE")
    
  } else if (model == "TSS") {
    #figcol <- c("prediction_hNPC-TSS", "mean_Log2RPM_hNPC", "log2RPM_NPC_GROseq", "log2TPM_NPC_CAGE")
    figcol <- c("prediction_hNPC-TSS", "mean_Log2RPM_hNPC", "log2TPM_NPC_CAGE")
    
  } else if (model == "Enh"){
    #figcol <- c("prediction_hNPC-TSS-Enh", "mean_Log2RPM_hNPC", "log2RPM_NPC_GROseq", "log2TPM_NPC_CAGE")
    figcol <- c("prediction_hNPC-TSS-Enh", "mean_Log2RPM_hNPC","log2TPM_NPC_CAGE")
    
  }
  
  pdf(file=paste0(outpath, y , "_", model, "_GRO_CAGE_plots_", dag, ".pdf"))
  
  pairs.panels(df[,..figcol], 
               method = "pearson", # correlation method
               hist.col = "#00AFBB",
               density = TRUE,  # show density plots
               ellipses = FALSE, # show correlation ellipses
               lm = TRUE, # should the correlation be a straight line
               pch = 20,
               #alpha = 0.5,
               rug = FALSE,
               #smoother = TRUE,
               #bg = c("#00AFBB", "#E7B800", "#FC4E07", "green4")[df$conc_int], # to change the colors needs pch 21
               main="Correlations between models, SuRE, and CAGE data"
  )
  
  pairs.panels(df[,..figcol], 
               method = "pearson", # correlation method
               hist.col = "#00AFBB",
               density = TRUE,  # show density plots
               ellipses = FALSE, # show correlation ellipses
               lm = TRUE, # should the correlation be a straight line
               pch = 20,
               #alpha = 0.5,
               rug = FALSE,
               smoother = TRUE,
               #bg = c("#00AFBB", "#E7B800", "#FC4E07", "green4")[df$conc_int], # to change the colors needs pch 21
               main="Correlations between models, SuRE, and CAGE data"
  )
  
  dev.off()
}



### read in parm file ###
parm <- fread(parm_results)
parm$mean_Log2RPM_hNPC <- as.numeric(parm$mean_Log2RPM_hNPC)

parm_tested <- parm[parm$FEAT %in% testedset$TSS, ]

### create a correlation plot just for the model comparison to SuRE
f1(parm, "all-promoters")
f1(parm_tested, "test-set")


### create correlation plot for all columns
f2(parm, "all-promoters")
f2(parm_tested, "test-set")


### also create separate plots to see the changes in correlation when you filter on an annotation ###
# use different ABC bins
a <- parm_tested[!is.na(parm_tested$max_ABC_score),]
a$log2_max_ABC_score <- log2(a$max_ABC_score)

bin1 <- a[a$max_ABC_score < 0.25, ]
bin2 <- a[a$max_ABC_score >= 0.25 & a$max_ABC_score < 0.5, ]
bin3 <- a[a$max_ABC_score >= 0.5 & a$max_ABC_score < 0.75, ]
bin4 <- a[a$max_ABC_score > 0.75, ]


f1(bin1, "test-set_ABCscore_bin1")
f1(bin2, "test-set_ABCscore_bin2")
f1(bin3, "test-set_ABCscore_bin3")
f1(bin4, "test-set_ABCscore_bin4")

f2(bin1, "test-set_ABCscore_bin1")
f2(bin2, "test-set_ABCscore_bin2")
f2(bin3, "test-set_ABCscore_bin3")
f2(bin4, "test-set_ABCscore_bin4")


# for the RNA tissue distribution
tissue1 <- parm_tested[parm_tested$`RNA tissue distribution` == "Detected in all", ]
tissue2 <- parm_tested[parm_tested$`RNA tissue distribution` == "Detected in many", ]
tissue3 <- parm_tested[parm_tested$`RNA tissue distribution` == "Detected in single", ]
tissue4 <- parm_tested[parm_tested$`RNA tissue distribution` == "Detected in some", ]
tissue5 <- parm_tested[parm_tested$`RNA tissue distribution` == "Not detected", ]

f1(tissue1, "test-set_detected-in-all")
f1(tissue2, "test-set_detected-in-many")
f1(tissue3, "test-set_detected-in-single")
f1(tissue4, "test-set_detected-in-some")
f1(tissue5, "test-set_not-detected")

f2(tissue1, "test-set_detected-in-all")
f2(tissue2, "test-set_detected-in-many")
f2(tissue3, "test-set_detected-in-single")
f2(tissue4, "test-set_detected-in-some")
f2(tissue5, "test-set_not-detected")





### comparison to the tissue disctribution ###
# here you color on distribution type and compare parm vs sure expression
#pplot <- ggplot(parm, aes(x=mean_Log2RPM_hNPC, y=log2_RPM_NPC_GROseq, color = parm$`RNA tissue distribution`)) +
#  geom_point(aes(size = parm$max_ABC_score)) +
#  geom_label(label=parm$Promoter, nudge_x = 0.005, nudge_y=0.005) +
#  theme_bw() +
#  labs(x="Measured promoter activity", y = "NPC GRO-seq (RPM)", color="RNA tissue distribution", size="Maximum ABC score") 


#ggplot(parm, aes(x=mean_Log2RPM_hNPC, y=log2_RPM_NPC_GROseq)) +
#  geom_point() +
#  theme_bw() +
#  labs(x="Measured promoter activity", y = "NPC GRO-seq (RPM)") 






### create all in one figure ###
#pplot <- ggplot(parm, aes(x=prediction_K562, y=RPM_NPCexp1, color = parm$`RNA tissue distribution`)) +
#  geom_point(aes(size = parm$max_ABC_score)) +
#  geom_label(label=parm$Promoter, nudge_x = 0.005, nudge_y=0.005) +
#  theme_bw() +
#  labs(x="PARM predicted score (K562)", y = "NPC GRO-seq (RPM)", color="RNA tissue distribution", size="Maximum ABC score") 



