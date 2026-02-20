library(data.table)
library(stringr)

### PATHS ###
dbpath <- "V:/ddata/CELB/poot/Eline Koornstra/Resources/Annotations/SNPs/dbSNP155_PARM_promoter_intersect/"
himpath <- "V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/03_promoter_mutagenesis/02_hNPC_TSS/ISM_nucleotides_delta0.5_ANNOTATED_EK250619.txt"

### PREPARE THE DBSNP155 FILES ###
# Adjust the path and pattern as needed
file_list <- list.files(path = dbpath, pattern = "promoters_set[0-9]+\\.csv$", 
                        full.names = TRUE)

# Read and combine
dt_list <- lapply(file_list, fread)
dt <- rbindlist(dt_list, use.names = TRUE, fill = TRUE)

# Keep only necessary columns
dt <- dt[, .(`#"chrom"`, chromStart, chromEnd, name, ref, altCount, alts)]
names(dt) <- c("chrom", "chromStart", "chromEnd", "name", "ref", "altCount", "alts")

# Keep only rows where ref is A/C/G/T
dt <- dt[ref %in% c("A", "C", "G", "T")]
 
# Split alts in a row for each alternative allele
dt <- dt[, .(alt = unlist(strsplit(alts, ","))), 
         by = .(chrom, chromStart, chromEnd, name, ref, altCount)]

# Filter alt to keep only A/C/G/T
dt <- dt[alt %in% c("A", "C", "G", "T")]

# remove duplicates
dt <- unique(dt)

# Column with 1-based coordinates
dt[, chromNum := str_remove(chrom, "chr")]  
dt[, pos1 := chromStart + 1]  
dt[, mutation_id := paste0(chromNum, ":", pos1, ":", ref, ":", alt)]


### PREPARE HIGH IMPACT FILE ###
him <- fread(himpath)


### OVERLAP HIM WITH DBSNP ###
him[, dbSNP155 := as.integer(mutation_id %in% dt$mutation_id)]

him_merged <- merge(him, dt, by = "mutation_id")

# get stats
print(him[, .N, by = dbSNP155])
print(unique(him[, .(mutation_id, dbSNP155)])[, .N, by = dbSNP155])

