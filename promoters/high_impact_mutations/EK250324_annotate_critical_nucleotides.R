library(data.table)
library(dplyr)
library(stringr)
library(tidyr)

# paths and run settings
cnpath <- "/gpfs/home6/ekoornstra/parm/02_promoter_mutagenesis/hNPC_TSS_ISM/"
cnname <- "ISM_nucleotides_delta0.5_EK250520.txt"

outpath <- "/gpfs/home6/ekoornstra/parm/02_promoter_mutagenesis/hNPC_TSS_ISM/"
outname <- "ISM_nucleotides_delta0.5_ANNOTATED_EK250520.txt"



### PREPARE FILE
print("preparing critical nucleotides file")

# read in file
cn <- fread(paste0(cnpath, cnname))

# create a separate row for each critical nucleotide
cn$strand_converted_Alt <- cn$strand_converted_critical_nucs
cn <- separate_rows(cn, strand_converted_Alt, sep = ",") %>% as.data.table()

# add variant column for comparisons
cn$chr <- gsub("chr", "", cn$chr)
cn$mutation_id <- paste0(cn$chr, ":", cn$pos_corrected, ":", cn$strand_converted_Ref, ":", cn$strand_converted_Alt)



### OVERLAP
## ClinVar VARIANTS
print("preparing clinvar file")
# prepare file
clinvar <- fread("/home/ekoornstra/resources/clinvar/clinvar_20250312.reformat.bed.gz")

cols <- c("#[1]CHROM", "[2]POS", "[4]REF", "[5]ALT", "[12]CLNDN", "[18]CLNSIG", "[22]CLNVC", "[27]MC", "[38]RS")
clinvar <- select(clinvar, all_of(cols))

names(clinvar) <- c("chrom", "pos", "ref", "alt", "clndn", "clnsig", "clnvc", "mc", "rs")
names(clinvar) <- paste0("cv_", names(clinvar))

clinvar$cv_variant_id <- paste0(clinvar$cv_chrom, ":", clinvar$cv_pos, ":", clinvar$cv_ref, ":", clinvar$cv_alt)


# merge with the critical nucleotides files
print("combining clinvar and critical nucleotides")

cn <- merge(cn, clinvar, by.x="mutation_id", by.y="cv_variant_id", all.x=TRUE)
cn <- unique(cn)


# indicate if the clinvar Alt allele is one of the critical nucleotides
#df <- df %>% 
#     mutate(cn_clinvar_match = c('0', '1')[1+str_detect(strand_converted_critical_nucs, as.character(cv_alt))])

#df <- df[df$cn_clinvar_match == 1, ]

#df <- select(df, all_of(c("chr_pos_ref", names(clinvar))))


# merge again with the original files
#cn <- merge(cn, df, by="chr_pos_ref", all.x=TRUE)

#cn <- unique(cn)


## SFARI GENES
print("preparing SFARI file")
# prepare file
sfari <- fread("/gpfs/home6/ekoornstra/resources/SFARI/SFARI-Gene_genes_01-13-2025release_03-24-2025export.csv")

cols <- c("gene-symbol", "ensembl-id", "gene-score", "syndromic")
sfari <- select(sfari, all_of(cols))

names(sfari) <- c("sfari_gene", "sfari_ensembl_id", "sfari_score", "sfari_syndromic")


# merge with critical nucleotides file
print("combining sfari and critical nucleotides")
cn <- merge(cn, sfari, by.x="promoter", by.y="sfari_gene", all.x = TRUE)


cn <- unique(cn)


## DDG2P GENES
print("preparing DDG2P file")
# prepare file
dd <- fread("/gpfs/home6/ekoornstra/resources/DDG2P/G2P_DD_2025-03-24.csv")

cols <- c("gene symbol", "disease name", "allelic requirement", "molecular mechanism")
dd <- select(dd, all_of(cols))

names(dd) <- c("dd_gene", "dd_disease", "dd_inheritance", "dd_mc")


# collapse genes that are linked to multiple disorders
print("collapsing rows of DDG2P file")
dd <- dd %>%
          group_by(dd_gene) %>%
          mutate(dd_disease = paste(dd_disease, collapse="|"),
                  dd_inheritance = paste(dd_inheritance, collapse = "|"),
                  dd_mc = paste(dd_mc, collapse = "|")) %>%
	  as.data.table()

# merge with critical nucleotides file
print("combining ddg2p and critical nucleotides")
cn <- merge(cn, dd, by.x="promoter", by.y="dd_gene", all.x = TRUE, allow.cartesian=TRUE)



### SAVE FILE
print("removing duplicate rows")
cn <- unique(cn)

print("saving file")
fwrite(cn, paste0(outpath, outname), sep='\t', quote=F, row.names=F)


