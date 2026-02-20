library(data.table)
library(dplyr)

# read in original file
df <- fread("/DATA/usr/e.koornstra/resources/eQTLs/Finucane_GTEx_finemapped/GTEx_49tissues_release1.tsv.bgz")

## FINEMAPPED VARIANTS ##
# get susie finemapping
susie <- df[df$method %like% "SUSIE", ]

# filter on PIP and credible set
susie <- susie[susie$pip >= 0.9 & susie$cs_id != "-1", ]

# only retain snvs and regular chromosomes
susie <- susie[(susie$allele1 == "A" | susie$allele1 == "C" | susie$allele1 == "G" | susie$allele1 == "T") & 
            (susie$allele2 == "A" | susie$allele2 == "C" | susie$allele2 == "G" | susie$allele2 == "T"), ]

susie$chromosome <- gsub("chr", "", susie$chromosome)
susie <- susie[susie$chromosome %in% c(1:22, "X", "Y"), ]

# save
fwrite(susie, "/DATA/usr/e.koornstra/resources/eQTLs/Finucane_GTEx_finemapped/GTEx_49tissues_SuSiE_PIP0.9_CredSet_SNVonly.txt.gz",
       sep = "\t", quote = F, row.names = F)



## CONTROL VARIANTS SET 1: PROMOTER AI ##
## SOMETHING IS WRONG WITH THIS SELECTION, I DONT GET THE SAME NUMBER OF VARIANTS FOR EACH TISSUE WHICH I WANTED ##
# get genes from the finemapped list
#ct <- df[df$gene %in% susie$gene, ]
#
# variants with a pip < 0.1 in each tissue
#ct <- ct[ct$method %like% "SUSIE", ]
#ct <- ct[, all_below_0.1 := all(pip < 0.1), by = .(gene, variant)]
#ct <- ct[ct$all_below_0.1 ==  TRUE, ]
#
# subset to only retain variants that were tested for each tissue
#n_tissues <- uniqueN(df$tissue)
#n_variant_tissue <- ct[, .N, by = variant][N == n_tissues, variant]
#ct <- ct[variant %in% n_variant_tissue]
#
# only snvs and normal chromosomes
#ct <- ct[(ct$allele1 == "A" | ct$allele1 == "C" | ct$allele1 == "G" | ct$allele1 == "T") & 
#           (ct$allele2 == "A" | ct$allele2 == "C" | ct$allele2 == "G" | ct$allele2 == "T"), ]
#
#ct$chromosome <- gsub("chr", "", ct$chromosome)
#ct <- ct[ct$chromosome %in% c(1:22, "X", "Y"), ]
#
# save
#fwrite(ct, "/DATA/usr/e.koornstra/resources/eQTLs/Finucane_GTEx_finemapped/GTEx_49tissues_CONTROLS_SuSiE_PIP0.1_alltissue_SNVonly.txt.gz",
#       sep = "\t", quote = F, row.names = F)






## CONTROL VARIANTS SET 2: ENFORMER ##
# filter on pip and method
negatives_all <- df[method == "SUSIE" & pip < 0.01]
negatives_all[, absZ := abs(z)]

# only retain snps on the correct chromosomes
negatives_all <- negatives_all[(negatives_all$allele1 == "A" | negatives_all$allele1 == "C" | negatives_all$allele1 == "G" | negatives_all$allele1 == "T") & 
                         (negatives_all$allele2 == "A" | negatives_all$allele2 == "C" | negatives_all$allele2 == "G" | negatives_all$allele2 == "T"), ]

negatives_all$chromosome <- gsub("chr", "", negatives_all$chromosome)
negatives_all <- negatives_all[negatives_all$chromosome %in% c(1:22, "X", "Y"), ]

# split on z scores for later
neg_gene <- negatives_all[absZ > 4]
neg_genomewide <- negatives_all[absZ > 6]

# counts per gene and tissue
pos_counts <- susie[, .N, by = .(gene, tissue)]
setnames(pos_counts, "N", "n_pos")

# match your controls with the finemapped variants
set.seed(123)

# try same-gene+tissue negatives
matched_gene_tissue <- neg_gene[pos_counts, on = .(gene, tissue), allow.cartesian = TRUE, nomatch = 0L][
  , {
    n <- unique(n_pos)
    if (.N >= n) .SD[sample(.N, n)] else .SD
  }, 
  by = .(gene, tissue)
]

# Check which gene+tissue groups still need more negatives
remaining <- pos_counts[!matched_gene_tissue, on = .(gene, tissue)]
remaining[, remaining_n := n_pos]

# Fallback: sample genome-wide negatives within same tissue
matched_genomewide <- remaining[, {
  t <- tissue[1L]
  n <- remaining_n[1L]
  
  candidates <- neg_genomewide[tissue == t]
  if (nrow(candidates)) candidates[sample(.N, min(.N, n))]
}, by = .(gene, tissue)]


# combine sets
negatives <- rbindlist(list(matched_gene_tissue, matched_genomewide), use.names = TRUE, fill = TRUE)

# save
fwrite(negatives, "/DATA/usr/e.koornstra/resources/eQTLs/Finucane_GTEx_finemapped/GTEx_49tissues_CONTROLS_SuSiE_matched_PIP0.01_SNVonly.txt.gz",
       sep = "\t", quote = F, row.names = F)



## RANDOM SET ##
pos_counts <- susie[, .N, by = .(gene, tissue)]
pos_counts[, n_rand := 2 * N]

dt_candidates <- df[!variant %in% susie$variant]
dt_candidates <- dt_candidates[method == "SUSIE"]

# only snvs and normal chromosomes
dt_candidates <- dt_candidates[(dt_candidates$allele1 == "A" | dt_candidates$allele1 == "C" | dt_candidates$allele1 == "G" | dt_candidates$allele1 == "T") & 
                         (dt_candidates$allele2 == "A" | dt_candidates$allele2 == "C" | dt_candidates$allele2 == "G" | dt_candidates$allele2 == "T"), ]

dt_candidates$chromosome <- gsub("chr", "", dt_candidates$chromosome)
dt_candidates <- dt_candidates[dt_candidates$chromosome %in% c(1:22, "X", "Y"), ]


# select random
set.seed(123)
random_eqtls <- dt_candidates[pos_counts, on = .(gene, tissue), allow.cartesian = TRUE][,
                                                                                        .SD[sample(.N, min(n_rand, .N))],
                                                                                        by = .(gene, tissue)
]


# save
fwrite(random_eqtls, "/DATA/usr/e.koornstra/resources/eQTLs/Finucane_GTEx_finemapped/GTEx_49tissues_CONTROLS_SuSiE_random_SNVonly.txt.gz",
       sep = "\t", quote = F, row.names = F)


## VCF FILES ##
# finemapped variants
susie_vcf <- data.table(
  `#CHROM` = susie$chromosome,
  POS = susie$end,
  ID = susie$variant,
  REF = susie$allele1,
  ALT = susie$allele2
)

susie_vcf <- unique(susie_vcf)

fwrite(susie_vcf, "/DATA/usr/e.koornstra/projects/PARM/01_GET_FASTA/01_VCF_FILES/SUSIE_finemapped_eQTLs_GTEx_v8.vcf",
       sep = "\t", quote = F, row.names = F)


# controls
#ct_vcf <- data.table(
#  `#CHROM` = ct$chromosome,
#  POS = ct$end,
#  ID = ct$variant,
#  REF = ct$allele1,
#  ALT = ct$allele2
#)
#
#ct_vcf <- unique(ct_vcf)
#
#fwrite(ct_vcf, "/DATA/usr/e.koornstra/projects/PARM/01_GET_FASTA/01_VCF_FILES/SUSIE-FINEMAP_control_eQTLs_GTEx_v8.vcf",
#       sep = "\t", quote = F, row.names = F)



neg_vcf <- data.table(
  `#CHROM` = negatives$chromosome,
  POS = negatives$end,
  ID = negatives$variant,
  REF = negatives$allele1,
  ALT = negatives$allele2
)

neg_vcf <- unique(neg_vcf)

fwrite(neg_vcf, "/DATA/usr/e.koornstra/projects/PARM/01_GET_FASTA/01_VCF_FILES/SUSIE_control_pip0.01_eQTLs_GTEx_v8.vcf",
       sep = "\t", quote = F, row.names = F)




r_vcf <- data.table(
  `#CHROM` = random_eqtls$chromosome,
  POS = random_eqtls$end,
  ID = random_eqtls$variant,
  REF = random_eqtls$allele1,
  ALT = random_eqtls$allele2
)

r_vcf <- unique(r_vcf)

fwrite(r_vcf, "/DATA/usr/e.koornstra/projects/PARM/01_GET_FASTA/01_VCF_FILES/SUSIE_random_eQTLs_GTEx_v8.vcf",
       sep = "\t", quote = F, row.names = F)

