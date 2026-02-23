library(data.table)
library(tidyverse)
library(GenomicRanges)


args = commandArgs(trailingOnly=TRUE)

### STEP 1: ASSIGN PATHS ###
processedpath <- args[1]
processedbase <- args[2] 
model <- args[3]

outpath <- args[4]
outname <- args[5]

orig <- args[6]


### STEP 2: ANNOTATE THE PREDICTION FILES ###
# new datatable
parm <- fread(paste0(processedpath, processedbase, "_centered_hNPC_", model, ".txt"))

#parm <- parm %>%
#  separate(col = variant_id, into = c("chr", "pos", "ref", "alt"), sep = "_", remove = FALSE)
#parm$chr <- gsub("chr", "", parm$chr)

#head(parm)


## STEP 2.1: ANNOTATE WITH ORIGINAL DATA FILE ##
of <- fread(orig)

# for clinvar
#setnames(of, old = c("#[1]CHROM", "[2]POS", "[3]ID", "[4]REF", "[5]ALT"), 
#         new = c("chr", "pos", "clinvar_id", "ref", "alt"))
#df <- merge(parm, of, by = "clinvar_id") # for clinvar

# for GWAS
vcf <- fread("/DATA/usr/e.koornstra/projects/PARM/01_GET_FASTA/01_VCF_FILES/GWAS_candidate_SCZ_EK251028.vcf")
vcf <- select(vcf, c("ID", "REF", "ALT"))
df <- merge(parm, of, by.x = "SNP_ID", by.y = "rsID") 
df <- merge(df, vcf, by.x = "SNP_ID", by.y = "ID")

# for eQTLs
#df <- merge(parm, of, by.x = "variant_id", by.y = "variant")

head(df)
  
## STEP 2.2: READ FILE AND CONVERT TO GRANGES OBJECT ##
print("making ranges file")
df$pos <- as.numeric(df$pos)

df_range <- GRanges(seqnames = Rle(df$chr), ranges = IRanges(start=df$pos, width = 1))
#df_range$variant_id <- df$variant_id
df_range$SNP_ID <- df$SNP_ID
#df_range$clinvar_id <- df$clinvar_id
  

## STEP 2.3: DNASE HYPSERSENSITIVE SITES ##
print("adding DHS")
  
# narrowpeak
n <- fread("/DATA/usr/e.koornstra/resources/DHS/hNPC_hg19_2020_DHS.bed")
names(n) <- c("chr", "start", "end", "V4", "V5", "V6", "V7", "V8", "V9", "V10")
n[, chr := sub("chr", "", chr)]
nr <- GRanges(seqnames=Rle(n$chr), ranges = IRanges(start=n$start, end=n$end))
  
closest <- distanceToNearest(df_range, subject = nr)
df_range$NPC_narrowpeak_DHS_dist <- NA
df_range$NPC_narrowpeak_DHS_dist[queryHits(closest)] <- mcols(closest)$distance
  



## STEP 2.3: PARM PROMOTERS AND ENHANCERS ##
# prepare the promoter and enhancer files
print("preparing promoter and enhancer files")
annot <- data.table()
for (i in 0:4) {
  ann <- fread(paste0("/DATA/usr/e.koornstra/resources/PARM_promenh/features_in_fold", i, ".bed"))
  annot <- rbind(annot, ann)
}

annot[, chr := sub("chr","",chr)]
annot <- annot %>% tidyr::separate(TSS, c("promenh", NA, NA), sep="_", remove=FALSE)

#p <- annot[annot$promenh == "0", ]
e <- annot[annot$promenh == "1", ]

p300 <- fread("/DATA/usr/e.koornstra/projects/PARM/01_GET_FASTA/02_BED_FILES/VF240227_all_tss_m300_p100.bed")
names(p300) <- c("chr", "start", "end", "promoter", "V1", "strand")
p300[, chr := sub("chr","",chr)]

p250 <- fread("/DATA/usr/e.koornstra/projects/PARM/01_GET_FASTA/02_BED_FILES/LBM20250409_all_TSSs_m250_p50_sequence_for_Eline.txt")
p250[, chr := sub("chr","",chr)]


# overlap with the parm results
# add promoter distances
pr <- GRanges(seqnames= Rle(p300$chr), ranges = IRanges(start = p300$start, end = p300$end))

closest <- distanceToNearest(df_range, subject = pr)
df_range$PARM_prom_m300p100_dist <- NA
df_range$PARM_prom_m300p100_dist[queryHits(closest)] <- mcols(closest)$distance


pr <- GRanges(seqnames= Rle(p250$chr), ranges = IRanges(start = p250$start, end = p250$end))

closest <- distanceToNearest(df_range, subject = pr)
df_range$PARM_prom_m250p50_dist <- NA
df_range$PARM_prom_m250p50_dist[queryHits(closest)] <- mcols(closest)$distance



# add enhancer distances
er <- GRanges(seqnames= Rle(e$chr), ranges = IRanges(start = e$start, end = e$end))

closest <- distanceToNearest(df_range, subject = er)
df_range$PARM_enh_dist <- NA
df_range$PARM_enh_dist[queryHits(closest)] <- mcols(closest)$distance



  
### STEP 2.4: ADD EVERYTHING TO ONE FILE ###
print("converting back to datatable")

# convert to datatable
dt <- as.data.table(df_range)
  
# add yes no columns
dt <- dt %>%
  mutate(NPC_narrowpeak_DHS = ifelse(NPC_narrowpeak_DHS_dist == 0, "1", "0")) %>%
  mutate(PARM_m300p100_promoter = ifelse(PARM_prom_m300p100_dist == 0, "1","0")) %>%
  mutate(PARM_m250p50_promoter = ifelse(PARM_prom_m250p50_dist == 0, "1","0")) %>%
  mutate(PARM_enhancer = ifelse(PARM_enh_dist == 0, "1","0")) 
  
  
# prepare file for next annotation round
newcols <- c("SNP_ID", "NPC_narrowpeak_DHS_dist", "NPC_narrowpeak_DHS", 
             "PARM_prom_m300p100_dist", "PARM_m300p100_promoter", "PARM_prom_m250p50_dist", "PARM_m250p50_promoter", 
             "PARM_enh_dist", "PARM_enhancer") # change snp id column name when necessary
  
dt <- select(dt, all_of(newcols))
  
dt <- merge(df, dt, by = "SNP_ID") # change this when necessary
  
  
  
  
### STEP 2.5: ADD TRANSCRIPTION FACTOR BINDING SITE OVERLAP ###
#print("overlapping with TFBS")
# load snp2tfbs file
#snp2tfbs.df <- read.delim("/DATA/usr/e.koornstra/resources/TFBS/snp2tfbs_JASPAR_CORE_2014_vert.txt.gz", header = FALSE, as.is = TRUE, )
#tf <- snp2tfbs.df[grepl("rs|ss", snp2tfbs.df$V1),]
#rm(snp2tfbs.df)
  
# reformat the file
#tf$V10 <- as.numeric(tf$V10)
#tf$ref.stronger.binding <- NA
  
# look at the scoredifferences column
#tf[tf$V10 > 0,"ref.stronger.binding"] <- 0
#tf[tf$V10 < 0,"ref.stronger.binding"] <- 1
  
# some of them have dots (no PWM) or equal values
#tf[tf$V8 == "." & !tf$V9 == "-" | tf$V8 == "." & !tf$V9 == "+","ref.stronger.binding"] <- 0
#tf[tf$V9 == "." & !tf$V8 == "-" | tf$V9 == "." & !tf$V8 == "+","ref.stronger.binding"] <- 1
#tf[tf$V8 == df$V9, "ref.stronger.binding"] <- 2
  
# add stronger binding to prediction file
#dt$ref.stronger.binding <- tf[match(dt$SNP_ID, tf$V1),"ref.stronger.binding"]
#dt$ref.stronger.binding[is.na(dt$ref.stronger.binding)] <- "no match"
  
# predicted expression
#dt$max_delta <- if_else(dt$parm_REF_score > dt$parm_ALT_score, "ref", "alt")
  
# add tf and conc columns
#tf$TF <- tf$V7
#dt$TF <- tf[match(dt$SNP_ID, tf$V1),"TF"]
#dt$Concordance <- if_else(dt$max_delta == "ref" & dt$ref.stronger.binding == 1, "concordant",
#                            if_else(dt$max_delta == "alt" & dt$ref.stronger.binding == 0, "concordant",
#                                    if_else(dt$max_delta == "ref" & dt$ref.stronger.binding == 0, "discordant",
#                                            if_else(dt$max_delta == "alt" & dt$ref.stronger.binding == 1, "discordant",
#                                                    if_else(dt$ref.stronger.binding == 2, "equal","no match")))))
  
  
  


### STEP 3: SAVE THE FILE ###
print("saving file")
fwrite(dt, paste0(outpath, outname, ".txt"), quote=F, row.names=F, sep='\t')














