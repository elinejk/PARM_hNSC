library(data.table)
library(tidyverse)

args = commandArgs(trailingOnly=TRUE)

# paths and arguments
parm_results <- args[1]
parm_base <- args[2]
model <- args[3]
outpath <- args[4]
dag <- args[5]
vcf <- args[6]


# write function to get summarized expression values
f1 <- function(x, y, z) {
  #get summarized expression values
  ref <- x[x$allele == "REF", ]
  alt <- x[x$allele == "ALT", ]
  
  if (model == "TSS") {
    ref <- ref %>%
      group_by(SNP_ID) %>%
      summarize(parm_REF_score = mean(prediction_hNPC_TSS))
    
    alt <- alt %>%
      group_by(SNP_ID) %>%
      summarize(parm_ALT_score = mean(prediction_hNPC_TSS))
    
  } else if (model == "TSS_EnhA") {
    ref <- ref %>%
      group_by(SNP_ID) %>%
      summarize(parm_REF_score = mean(prediction_hNPC_TSS_Enh))
    
    alt <- alt %>%
      group_by(SNP_ID) %>%
      summarize(parm_ALT_score = mean(prediction_hNPC_TSS_Enh))
    
  } else if (model == "TSS_old") {
    ref <- ref %>%
      group_by(SNP_ID) %>%
      summarize(parm_REF_score = mean(prediction_hNPC_TSS_old))
    
    alt <- alt %>%
      group_by(SNP_ID) %>%
      summarize(parm_ALT_score = mean(prediction_hNPC_TSS_old))
    
  }

  refalt <- merge(ref, alt, by = "SNP_ID")
  refalt$delta <- refalt$parm_REF_score - refalt$parm_ALT_score
  
  # subset on columns and rename them
  refalt <- select(refalt, all_of(c("SNP_ID", "parm_REF_score", "parm_ALT_score", "delta")))
  
  if (model == "TSS") {
    names(refalt)[names(refalt) == 'parm_REF_score'] <- paste0('parm_hNPC_TSS_REF_score_' , y)
    names(refalt)[names(refalt) == 'parm_ALT_score'] <- paste0('parm_hNPC_TSS_ALT_score_', y)
    names(refalt)[names(refalt) == 'delta'] <- paste0('delta_hNPC_TSS_', y)  
    
  } else if (model == "TSS_EnhA") {
    names(refalt)[names(refalt) == 'parm_REF_score'] <- paste0('parm_hNPC_TSS_Enh_REF_score_' , y)
    names(refalt)[names(refalt) == 'parm_ALT_score'] <- paste0('parm_hNPC_TSS_Enh_ALT_score_', y)
    names(refalt)[names(refalt) == 'delta'] <- paste0('delta_hNPC_TSS_Enh_', y)
    
  } else if (model == "TSS_old") {
    names(refalt)[names(refalt) == 'parm_REF_score'] <- paste0('parm_hNPC_TSS_old_REF_score_' , y)
    names(refalt)[names(refalt) == 'parm_ALT_score'] <- paste0('parm_hNPC_TSS_old_ALT_score_', y)
    names(refalt)[names(refalt) == 'delta'] <- paste0('delta_hNPC_TSS_old_', y)
    
  }
  
  # save files so you can later merge them
  # these files will be deleted when the .sh script is done running
  fwrite(refalt, paste0(outpath, dag, "_", parm_base, z, "_", y, "_", model, ".txt"))
  

}


# empty dataframe
fin <- data.table()

#files <- 1:10
files <- ""

# run loop
for (i in files){
  # read PARM results
  print("reading in parm files")
  parm <- fread(paste0(parm_results, parm_base, i, "_hNPC_", model, ".txt"))
 
  # reformat PARM results if necessary, otherwise add header
  if (model == "TSS") {
    names(parm) <- c("sequence", "header", "prediction_hNPC_TSS0", "prediction_hNPC_TSS1", 
                     "prediction_hNPC_TSS2", "prediction_hNPC_TSS3", "prediction_hNPC_TSS4")

    parm$prediction_hNPC_TSS <- rowMeans(subset(parm, select = c(prediction_hNPC_TSS0, prediction_hNPC_TSS1, 
                                                                 prediction_hNPC_TSS2, prediction_hNPC_TSS3, 
                                                                 prediction_hNPC_TSS4)))
    
  } else if (model == "TSS_EnhA") {
    names(parm) <- c("header", "prediction_hNPC_TSS_Enh")
    
  } else if (model == "TSS_old") {
    names(parm) <- c("header", "prediction_hNPC_TSS_old")
    
  }

  parm <- parm %>%
    separate(col = header, into = c("SNP_ID", "allele", "strand", "minus", "plus"), sep = "_", remove = FALSE)
  
  
  # get alternative spacing files
  print("getting expression values for the different spacings")
  spaced <- parm[parm$minus == "m150" | parm$minus == "m300" | parm$minus == "m450", ]
  centered <- parm[parm$minus == "m300", ]
  
  # run the function for the three different files
  f1(parm, "spaced_50bp", i)
  f1(spaced, "spaced_150bp", i)
  f1(centered, "centered", i)
  
  
  # create a merged file
  print("creating a file containing everything")
  runs <- c("spaced_50bp", "spaced_150bp", "centered")
  
  a <- fread(paste0(outpath, dag, "_", parm_base, i, "_spaced_50bp_", model, ".txt"))
  b <- fread(paste0(outpath, dag, "_", parm_base, i, "_spaced_150bp_", model, ".txt"))
  d <- fread(paste0(outpath, dag, "_", parm_base, i, "_centered_", model, ".txt"))
  
  m <- merge(a, b, by="SNP_ID")
  mm <- merge(m, d, by="SNP_ID")
  
  # add information from the annotated files, could also be from the vcf files
  snps <- fread(vcf)
  annot <- merge(snps, mm, by.x = "SNP_ID", by.y = "SNP_ID")
  
  fin <- rbind(fin, annot)

  
}

fwrite(fin, paste0(outpath, dag, "_", model, "_combined-spacing_processed.txt"), sep='\t', quote=F, row.names=F)





