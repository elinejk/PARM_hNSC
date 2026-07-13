library(data.table)
library(dplyr)
library(ggplot2)
library(RColorBrewer)
library(ggpubr)

### PATHS ###
inpath <- "V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/01_PARM/06_eQTLs/01_COMBINED_PREDICTIONS/SUSIE_finemapped_eQTLs_GTEx_v8_ISM_SNP-predict_ANNOTATED_11092025.txt"
eqtlpath <- "V:/ddata/CELB/poot/Eline Koornstra/Resources/Annotations/eQTLs/GTEX_V8/cisQTL/"
outpath <- "V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/01_PARM/06_eQTLs/01_COMBINED_PREDICTIONS/EK260320_SUSIE_finemapped_eQTLs_GTEx_v8_sumstats_filter0.1.txt"
plotpath <- "V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/01_PARM/06_eQTLs/03_PLOTS/"

### LOAD PARM EQTL FILE ###
parm <- fread(inpath)

# Add additional columns
parm$final_delta <- ifelse(is.na(parm$snp_prom_stranded_ALT_value), parm$delta, parm$snp_prom_stranded_ALT_value)
parm$abs_fdelta <- abs(parm$final_delta)
parm$fdelta_bin <- cut(parm$abs_fdelta, breaks=c(0, 0.1, 0.3, 0.5, Inf),
                     labels=c("0-0.1", "0.1-0.3","0.3-0.5", "above 0.5"),
                     include.lowest = TRUE)


### START LOOP TO ADD GTEX EQTL DATA ###
## get tissue names
tissues <- unique(parm$tissue)

## empty data table for results
results <- data.table()

## loop
for (i in tissues) {
  # read in GTEx file and subset
  eqtl <- fread(paste0(eqtlpath, i, ".v8.signif_variant_gene_pairs.txt.gz"))
  
  eqtl <- select(eqtl, c("variant_id", "gene_id", "slope"))
  names(eqtl) <- c("variant_hg38", "gene", "GTEx_slope")
  
  # subset parm 
  df <- parm[parm$tissue == i, ]
  
  # merge on variant id and gene
  df <- merge(df, eqtl, by = c("variant_hg38", "gene"))
  
  # add to results data table
  results <- rbind(results, df)

}


### CALCULATE CONCORDANCE FOR EACH TISSUE ###
## Function to calculate the concordance
same_sign <- function(x, y) {
  sign(x) == sign(y) & x != 0 & y != 0  # zeros are not counted as concordant
}


## Collapse to per-variant summary first
variant_level <- results %>%
  group_by(tissue, variant_hg38) %>%
  summarise(
    any_f = any(!is.na(final_delta)),
    any_f_filtered = any(!is.na(final_delta) & abs(final_delta) > 0.1),
    same_sign_f = any(same_sign(-GTEx_slope, final_delta), na.rm = TRUE),
    same_sign_f_filtered = any(same_sign(-GTEx_slope, final_delta) & abs(final_delta) > 0.1, na.rm = TRUE),
    
    .groups = "drop"
  )


## Now summarise per tissue
summary_table <- variant_level %>%
  group_by(tissue) %>%
  summarise(
    n_total = n(),
    
    # Full set
    n_slope_f = sum(any_f),
    n_slope_f_same = sum(any_f & same_sign_f),
    perc_slope_f_same = ifelse(n_slope_f > 0, n_slope_f_same / n_slope_f * 100, NA),
    
    # Filtered
    n_slope_f_filtered = sum(any_f_filtered),
    n_slope_f_filtered_same = sum(any_f_filtered & same_sign_f_filtered),
    perc_slope_f_filtered_same = ifelse(n_slope_f_filtered > 0, n_slope_f_filtered_same / n_slope_f_filtered * 100, NA),
    
    .groups = "drop"
    
  )

View(summary_table)


## save summary table
fwrite(summary_table, outpath, sep='\t', quote=F, row.names=F)


### CREATE A PLOT TO SHOW THE PERCENTAGES ###
## If there are less than 10 eQTLs tested, change the concordance to NA
st <- as.data.table(summary_table)

st$perc_slope_f_same[st$n_slope_f < 10] <- NA
st$perc_slope_f_filtered_same[st$n_slope_f_filtered < 10] <- NA

# Cleveland plot
f_plot <- ggplot(st) +
  geom_segment(aes(x=tissue, xend=tissue, y=perc_slope_f_same, yend=perc_slope_f_filtered_same), color = "#ff7f00") +
  geom_point(aes(x=tissue, y=perc_slope_f_same), color = "#bebebe", size = 3) +
  geom_point(aes(x=tissue, y=perc_slope_f_filtered_same), color = "#ff7f00", size = 3) +
  #coord_flip() +
  ylim(c(0,100)) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  xlab("") + ylab("Concordance (%)")

ggsave(paste0(plotpath, "EK260320_SUSIE_finemapped_eQTLs_GTEx_v8_ISM_concordance_cleveland.pdf"), f_plot, height = 4.5, width = 10)




