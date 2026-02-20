library(data.table)
library(tidyverse)

#!/usr/bin/env Rscript
args = commandArgs(trailingOnly=TRUE)

# paths
parm_results <- args[1]
outfile <- args[2]
model <- args[3] # TSS_old = old model, TSS = new TSS model, Enh = new TSS and ENH model


# read PARM results
if (model == "TSS_old") {
  parm_or <- fread(parm_results)
  names(parm_or) <- c("sequence", "header", "prediction_hNPC-TSS-old")
  
  parm <- select(parm_or, all_of(c("header", "prediction_hNPC-TSS-old")))
  
} else if (model == "TSS"){
  parm_or <- fread(parm_results)
  names(parm_or) <- c("sequence", "header", "hNPC_SuRE4n_TSS_fold0", "hNPC_SuRE4n_TSS_fold1", 
                      "hNPC_SuRE4n_TSS_fold2", "hNPC_SuRE4n_TSS_fold3", "hNPC_SuRE4n_TSS_fold4")
  
  parm_or$`prediction_hNPC-TSS` <- rowMeans(parm_or[, c("hNPC_SuRE4n_TSS_fold0", "hNPC_SuRE4n_TSS_fold1", 
                                                          "hNPC_SuRE4n_TSS_fold2", "hNPC_SuRE4n_TSS_fold3", 
                                                          "hNPC_SuRE4n_TSS_fold4")])
  
  parm <- select(parm_or, all_of(c("header", "hNPC_SuRE4n_TSS_fold0", "hNPC_SuRE4n_TSS_fold1", 
                                   "hNPC_SuRE4n_TSS_fold2", "hNPC_SuRE4n_TSS_fold3", 
                                   "hNPC_SuRE4n_TSS_fold4", "prediction_hNPC-TSS")))
  
} else if (model == "Enh") {
  parm <- fread(parm_results)
  names(parm) <- c("header", "prediction_hNPC-TSS-Enh")
}


# reformat PARM results
parm <- parm %>%
  separate(col = header, into = c("promoter_id", NA), sep = "::", remove = FALSE) %>%
  separate(col = promoter_id, into = c("Promoter", "Chr", "Start", "End", "Strand"), sep = "_", remove = FALSE) 
#%>%
#  separate(col = Position, into = c("Coordinates", "Strand"), sep = "\\(", remove = TRUE) %>%
#  separate(col = Coordinates, into = c("Start", "End"), sep = "-", remove = TRUE)

parm$Strand <- sub("strand", "", parm$Strand)

# save file
fwrite(parm, paste0(outfile), sep='\t', quote=F, row.names=F)



