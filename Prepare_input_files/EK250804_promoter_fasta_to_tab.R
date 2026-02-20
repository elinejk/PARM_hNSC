### BASE R CODE TO CONVERT FASTA FILE TO A TAB SEPARATED FILE ###

# Read the file
fasta <- readLines("/DATA/usr/e.koornstra/projects/PARM/01_GET_FASTA/03_FASTA_FILES/02_ALL_PROMOTERS/VF240227_all_tss_m300_p100.fasta")


# Identify the names of the sequences
header_indices <- grep("^>", fasta)
header_indices <- c(header_indices, length(fasta) + 1)


# Prepare a result list
results <- list()


# Loop over each header and extract the columns
for (i in seq_along(header_indices[-length(header_indices)])) {
  header_line <- fasta[header_indices[i]]
  sequence_lines <- fasta[(header_indices[i] + 1):(header_indices[i + 1] - 1)]
  
  # Get fasta sequence
  sequence <- paste(sequence_lines, collapse = "") 
  
  # Remove ">" from header
  header <- sub("^>", "", header_line)
  
  # Split header
  parts <- strsplit(header, "::")[[1]]
  promoter_enst <- parts[1]
  loc_strand <- parts[2]
  
  # Get promoter and transcript information
  matches_promoter <- regmatches(promoter_enst, regexec("^(.*)_((ENST[0-9]+(?:\\.[0-9]+)?))$", promoter_enst))[[1]]
  
  if (length(matches_promoter) == 4) {
    promoter <- matches_promoter[2]
    enst <- matches_promoter[3] 
  } else {
    promoter <- NA
    enst <- NA
  }
  

  # Get position information
  matches <- regmatches(loc_strand, regexec("^(chr[^:]+):(\\d+)-(\\d+)\\(([-+])\\)$", loc_strand))[[1]]
  
  chr <- matches[2]
  start <- as.numeric(matches[3])
  end <- as.numeric(matches[4])
  strand <- matches[5]
  
  # Get TSS position
  TSS_pos <- if (strand == "+") start + 300 else start + 100
  
  # Save results
  results[[i]] <- data.frame(
    chr = chr,
    start = start,
    end = end,
    strand = strand,
    ENS_ID = enst,
    promoter = promoter,
    TSS_pos = TSS_pos,
    sequence = sequence,
    stringsAsFactors = FALSE
  )
}


# Combine all rows into one data.frame
df <- do.call(rbind, results)


# Save results
write.table(df, "/DATA/usr/e.koornstra/projects/PARM/01_GET_FASTA/02_BED_FILES/EK20250804_all_TSSs_m300_p100_sequence.txt", 
            sep = "\t", quote = FALSE, row.names = FALSE)
