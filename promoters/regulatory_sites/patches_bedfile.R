library(data.table)
library(tidyverse)

# paths
parm_path <- "/gpfs/home6/ekoornstra/parm/in_silico_mutagenesis/hNPC_TSS_ISM/hits_filtered.txt"
outpath <- "/gpfs/home6/ekoornstra/parm/in_silico_mutagenesis/hNPC_TSS_ISM/EK250401_filtered_hits_all_promoters_hNPC_TSS.bed.gz"

# read in parm file
parm <- fread(parm_path)

# turn basename column into multiple columns
print("split basename column, add strand based start and end positions of the promoter")
parm <- parm %>%
	separate(col = promoter_id, into = c("gene.id", "chr", "prom_start", "prom_end", "strand"), sep = "_", remove = FALSE) %>%
	mutate(prom_dir_start = ifelse(strand == "strand+", prom_start, prom_end)) %>% 
	mutate(prom_dir_end = ifelse(strand == "strand+", prom_end, prom_start))

# add position of the TSS
print("determine the tss position")
parm$prom_start <- as.numeric(parm$prom_start)
parm$prom_end <- as.numeric(parm$prom_end)
parm <- parm %>%
	mutate(tss_pos = ifelse(strand == "strand+", prom_start + 250, prom_start + 51))

# add location of the patch
print("add the location of the patch, keeping the strand in mind")
parm$start <- as.numeric(parm$start)
parm$end <- as.numeric(parm$end)

parm <- parm %>%
	mutate(patch_dir_start = ifelse(strand == "strand+", prom_start + start, prom_end - start)) %>%
	mutate(patch_dir_end = ifelse(strand == "strand+", prom_start + end, prom_end - end))

# indicate if the patch is upstream or downstream
print("is the patch upstream or downstream of the tss")
parm <- parm %>%
	mutate(dist_start_to_tss = tss_pos - patch_dir_start) %>%
	mutate(location = ifelse(strand == "strand+" & patch_dir_start > tss_pos, "downstream",
				ifelse(strand == "strand-" & patch_dir_start < tss_pos, "downstream", "upstream")))
        
# create a separate column for the tf.id
print("add a tf column")
parm <- parm %>%
	separate(col = name_motif, into = c("tf.id", NA), sep = "_", remove = FALSE)


# reorder the file
print("reorder the file")
cols <- c("gene.id", "tf.id", "promoter_id", "name_motif",  "rho", 
	  "chr", "prom_dir_start", "prom_dir_end", "strand", "tss_pos", 
	  "patch_dir_start", "patch_dir_end", "dist_start_to_tss", "location", 
	  "att", "att_x_PFM", "length_motif", "sum_motif", "passes_cutoff", "function",
	  "start", "end")

parm <- select(parm, all_of(cols))

# save file
print("save the file")
fwrite(parm, outpath, sep ='\t', quote=F, row.names=F)
