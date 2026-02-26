library(data.table)
library(stringr)
library(dplyr)

## PATHS
# path
dtpath <- "/home/ekoornstra/parm/02_promoter_mutagenesis/hNPC_TSS_ISM/LB20250306_ISM_results"
outpath <- "/home/ekoornstra/parm/02_promoter_mutagenesis/hNPC_TSS_ISM/"
outname <- "ISM_nucleotides_delta0.5_EK250520.txt"

# delta cut off
dscore <- 0.5
  
# Create an empty list to store all processed data.tables
all_data <- list()

# List all subdirectories within directory A
folders <- list.dirs(dtpath, full.names = TRUE, recursive = TRUE)[-1]  # Removing the root directory



# Create a function to check the threshold
check_threshold <- function(row, columns_to_check, threshold) {
  # Initialize an empty vector to store columns that meet the threshold condition
  met_columns <- c()

  # Loop through each column in the row for the given columns
  for (col in columns_to_check) {
    value <- row[[col]]  # Get the value from the current column
    
    # Check if the value meets the threshold condition
    if (value > threshold | value < -threshold) {
      met_columns <- c(met_columns, col)  # Add column name to met_columns if condition is met
    }
  }
  
  # Return the column names that meet the condition as a comma-separated string
  if (length(met_columns) > 0) {
    return(paste(met_columns, collapse = ","))
  } else {
    return(NA)  # Return NA if no columns meet the condition
  }
}




## RUN THE LOOP
# Process each folder
for (folder in folders) {
  # List files starting with 'mutagenesis_' in the current folder
  files <- list.files(folder, pattern = "^mutagenesis_", full.names = TRUE)
  
  # Process each file
  for (file in files) {
    # Read the file
    dt <- fread(file)
    
    # Add a column indicating which file it is
    dt[, filename := basename(file)]

    
    # Columns you wish to check
    dcolumns <- c("A", "C", "G", "T")
    

    # FILTER file checking for ANY dcolumn to meet the dscore cutoff
    dt_filtered <- dt[apply(dt[, ..dcolumns], 1, function(row) any(row < -dscore | row > dscore)), ]


    
    # Add the processed data.table to the list (only the filtered rows)
    all_data[[length(all_data) + 1]] <- dt_filtered
    
    
    # Print a message that a file is done
    cat("Processed file:", file, "\n")
  }
}




## SAVE THE RESULTS
# The results were stored in a list, so you need to merge them into a data table
combined_dt <- rbindlist(all_data)


# Add a column indicating WHICH dcolumns meet the dscore cutoff
dcolumns <- c("A", "C", "G", "T")
combined_dt[, high_impact_alleles := apply(.SD, 1, check_threshold, 
				            columns_to_check = dcolumns, threshold = dscore), .SDcols = dcolumns]
                                                   

# Add column that indicate the ref and the critical nucleotides corrected for the strand
complement_nt <- function(nt) {
  nt <- toupper(nt)
  recode(nt, "A" = "T", "T" = "A", "C" = "G", "G" = "C", .default = nt)
}

combined_dt[, strand_converted_Ref := ifelse(strand == "-", complement_nt(Ref), Ref)]

combined_dt[, sc_high_impact := ifelse(
  strand == "-",
  sapply(high_impact_alleles, function(nucs) {
    if (is.na(nucs)) return(NA_character_)
    nuc_list <- strsplit(nucs, ",")[[1]]
    converted <- complement_nt(nuc_list)
    paste(converted, collapse = ",")
  }),
  high_impact_alleles
)]


# Add a column with the corrected position
combined_dt$pos_corrected <- ifelse(strand == "+", combined_dt$pos + 1, combined_dt$pos)

# Add alternative alleles converted to the plus strand, and create one row for each altnerative allele
combined_dt$strand_converted_Alt <- combined_dt$sc_high_impact
combined_dt <- separate_rows(combined_dt, strand_converted_Alt, sep = ",") %>% 
  as.data.table()

# add variant column for comparisons
cn$chr <- gsub("chr", "", cn$chr)
cn$mutation_id <- paste0(cn$chr, ":", cn$pos_corrected, ":", cn$strand_converted_Ref, ":", cn$strand_converted_Alt)

														

# Save the combined result to a single file
output_file <- paste0(outpath, outname)
fwrite(combined_dt, output_file, sep = '\t', quote = F, row.names = F)


# Print a message after saving
cat("All processed data saved to:", output_file, "\n")


