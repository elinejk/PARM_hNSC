library(data.table)
library(tidyverse)

args = commandArgs(trailingOnly=TRUE)

# paths and arguments
parm_results <- args[1]
parm_base <- args[2]
model <- args[3]
outpath <- args[4]



# write function to get summarized expression values
f1 <- function(x) {
  #get summarized expression values
  ref <- x[x$allele == "REF", ]
  alt <- x[x$allele == "ALT", ]
  
  if (model == "TSS") {
    ref <- ref %>%
      group_by(variant_id) %>%
      summarize(parm_REF_score = mean(prediction_hNPC_TSS))
    
    alt <- alt %>%
      group_by(variant_id) %>%
      summarize(parm_ALT_score = mean(prediction_hNPC_TSS))
    
  } else if (model == "TSS_EnhA") {
    ref <- ref %>%
      group_by(variant_id) %>%
      summarize(parm_REF_score = mean(prediction_hNPC_TSS_Enh))
    
    alt <- alt %>%
      group_by(variant_id) %>%
      summarize(parm_ALT_score = mean(prediction_hNPC_TSS_Enh))
    
  } 
  
  refalt <- merge(ref, alt, by = "variant_id")
  refalt$delta <- refalt$parm_REF_score - refalt$parm_ALT_score
  
  # subset on columns and rename them
  refalt <- select(refalt, all_of(c("variant_id", "parm_REF_score", "parm_ALT_score", "delta")))

  
  # save files so you can later merge them
  # these files will be deleted when the .sh script is done running
  fwrite(refalt, paste0(outpath, parm_base, "_centered_hNPC_", model, ".txt"))
  
  
}



## MAIN BODY OF THE SCRIPT
files <- 1:4

results <- data.table()

# run loop to combine files
for (i in files){
  print("reading in parm files")
  parm <- fread(paste0(parm_results, parm_base, "_split", i, "_EK250519_", model, ".txt"))
  
  # reformat PARM results if necessary, otherwise add header
  if (model == "TSS") {
    parm <- subset(parm, select=-c(sequence))
    names(parm) <- c("header", "prediction_hNPC_TSS") # newest PARM version
    
  } else if (model == "TSS_EnhA") {
    names(parm) <- c("header", "prediction_hNPC_TSS_Enh")
    
  } 
  
  parm <- parm %>%
    separate(col = header, into = c("chr", "pos", "ref", "alt", "build", "allele", "strand", "minus", "plus"), sep = "_", remove = FALSE)
  
  parm$variant_id <- paste0(parm$chr, "_", parm$pos, "_", parm$ref, "_", parm$alt, "_", parm$build)
  
  
  # merge the files
  results <- rbind(results, parm)
  
}


# run the function to get PARM prediction scores at the SNP/mutation level
# this function also saves the file
f1(results)
  








