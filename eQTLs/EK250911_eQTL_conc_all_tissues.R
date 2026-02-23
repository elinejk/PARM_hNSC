library(data.table)
library(dplyr)
library(ggplot2)
library(RColorBrewer)
library(ggpubr)

### PATHS ###
inpath <- "V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/07_eQTLs/GTEx_v8/SUSIE_finemapped_eQTLs_GTEx_v8_ISM_SNP-predict_ANNOTATED_11092025.txt"
eqtlpath <- "V:/ddata/CELB/poot/Eline Koornstra/Resources/Annotations/eQTLs/GTEX_V8/cisQTL/"
#outpath <- "V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/07_eQTLs/GTEx_v8/SUSIE-FINEMAP_control_eQTLs_GTEx_v8_sumstats_filter0.1_06102025.txt"
plotpath <- "V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/07_eQTLs/GTEx_v8/"

### LOAD PARM EQTL FILE ###
parm <- fread(inpath)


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
    # ISM checks
    any_ISM = any(!is.na(snp_prom_stranded_ALT_value)),
    any_ISM_filtered = any(!is.na(snp_prom_stranded_ALT_value) & abs(snp_prom_stranded_ALT_value) > 0.1),
    same_sign_ISM = any(same_sign(-GTEx_slope, snp_prom_stranded_ALT_value), na.rm = TRUE),
    same_sign_ISM_filtered = any(same_sign(-GTEx_slope, snp_prom_stranded_ALT_value) & abs(snp_prom_stranded_ALT_value) > 0.1, na.rm = TRUE),
    
    # Variant checks
    any_variant = any(!is.na(delta)),
    any_variant_filtered = any(!is.na(delta) & abs(delta) > 0.1),
    same_sign_variant = any(same_sign(-GTEx_slope, delta), na.rm = TRUE),
    same_sign_variant_filtered = any(same_sign(-GTEx_slope, delta) & abs(delta) > 0.1, na.rm = TRUE),
    .groups = "drop"
  )


## Now summarise per tissue
summary_table <- variant_level %>%
  group_by(tissue) %>%
  summarise(
    n_total = n(),
    
    # ISM
    n_slope_ISM = sum(any_ISM),
    n_slope_ISM_same = sum(any_ISM & same_sign_ISM),
    perc_slope_ISM_same = ifelse(n_slope_ISM > 0, n_slope_ISM_same / n_slope_ISM * 100, NA),
    
    # ISM filtered
    n_slope_ISM_filtered = sum(any_ISM_filtered),
    n_slope_ISM_filtered_same = sum(any_ISM_filtered & same_sign_ISM_filtered),
    perc_slope_ISM_filtered_same = ifelse(n_slope_ISM_filtered > 0, n_slope_ISM_filtered_same / n_slope_ISM_filtered * 100, NA),
    
    # Variant
    n_slope_variant = sum(any_variant),
    n_slope_variant_same = sum(any_variant & same_sign_variant),
    perc_slope_variant_same = ifelse(n_slope_variant > 0, n_slope_variant_same / n_slope_variant * 100, NA),
    
    # Variant filtered
    n_slope_variant_filtered = sum(any_variant_filtered),
    n_slope_variant_filtered_same = sum(any_variant_filtered & same_sign_variant_filtered),
    perc_slope_variant_filtered_same = ifelse(n_slope_variant_filtered > 0, n_slope_variant_filtered_same / n_slope_variant_filtered * 100, NA),
    .groups = "drop"
  )

View(summary_table)


## save summary table
fwrite(summary_table, outpath, sep='\t', quote=F, row.names=F)


### CREATE A PLOT TO SHOW THE PERCENTAGES ###
## If there are less than 10 eQTLs tested, change the concordance to NA
st <- as.data.table(summary_table)

st$perc_slope_ISM_same[st$n_slope_ISM < 10] <- NA
st$perc_slope_ISM_filtered_same[st$n_slope_ISM_filtered < 10] <- NA
st$perc_slope_variant_same[st$n_slope_variant < 10] <- NA
st$perc_slope_variant_filtered_same[st$n_slope_variant_filtered < 10] <- NA


## ISM
ism_plot <- ggplot(st) +
  geom_segment(aes(x=tissue, xend=tissue, y=perc_slope_ISM_same, yend=perc_slope_ISM_filtered_same), color = "#ff7f00") +
  geom_point(aes(x=tissue, y=perc_slope_ISM_same), color = "grey", size = 3) +
  geom_point(aes(x=tissue, y=perc_slope_ISM_filtered_same), color = "#ff7f00", size = 3) +
  coord_flip() +
  ylim(c(0,100)) +
  theme_bw() +
  xlab("") + ylab("Concordance (%)")

ggsave(paste0(plotpath, "SUSIE_finemapped_eQTLs_GTEx_v8_ISM_concordance_cleveland_21102025.pdf"), ism_plot, height = 7, width = 5)

## Variant
var_plot <- ggplot(st) +
  geom_segment(aes(x=tissue, xend=tissue, y=perc_slope_variant_same, yend=perc_slope_variant_filtered_same), color = "#ff7f00") +
  geom_point(aes(x=tissue, y=perc_slope_variant_same), color = "grey", size = 3) +
  geom_point(aes(x=tissue, y=perc_slope_variant_filtered_same), color = "#ff7f00", size = 3) +
  coord_flip() +
  ylim(c(0,100)) +
  theme_bw() +
  xlab("") + ylab("Concordance (%)")

ggsave(paste0(plotpath, "SUSIE_finemapped_eQTLs_GTEx_v8_variant_concordance_cleveland_21102025.pdf"), var_plot, height = 7, width = 5)


## Variant - brain
brain <- st[st$tissue %like% "Brain_", ]

b_plot <- ggplot(brain) +
  geom_segment(aes(x=tissue, xend=tissue, y=perc_slope_variant_same, yend=perc_slope_variant_filtered_same), color = "#ff7f00") +
  geom_point(aes(x=tissue, y=perc_slope_variant_same), color = "grey", size = 3) +
  geom_point(aes(x=tissue, y=perc_slope_variant_filtered_same), color = "#ff7f00", size = 3) +
  ylim(c(0,100)) +
  theme_bw() +
  xlab("") + ylab("Concordance (%)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))

ggsave(paste0(plotpath, "SUSIE_finemapped_eQTLs_GTEx_v8_brain_variant_concordance_cleveland_27102025.pdf"), b_plot, height = 4.5, width = 7)





## Prepare the datatable for the other plot types
sumstat <- select(st, all_of(c("tissue", "perc_slope_ISM_same", "perc_slope_ISM_filtered_same",
                               "perc_slope_variant_same", "perc_slope_variant_filtered_same")))

sumstat <- melt(sumstat, id.vars = "tissue", variable.name = "type", value.name = "percentage")


sumstat[, type := factor(type, levels = c("perc_slope_ISM_same", "perc_slope_ISM_filtered_same", 
                                          "perc_slope_variant_same", "perc_slope_variant_filtered_same"))]


## Create dotplot
res <- results[abs(results$delta) > 0.1, ]
dotplot <-  ggplot(res, aes(x = -GTEx_slope, y = delta, color = tissue)) +
  geom_point(alpha = 0.5) +
  geom_smooth(method = "lm", se=FALSE, color = "black") +
  stat_cor(aes(label = after_stat(r.label)), label.y = 1.7, label.x = 0.1) +
  #geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_hline(yintercept = 0.1, linetype = "dashed") +
  geom_hline(yintercept = -0.1, linetype = "dashed") +
  ylim(-2, 2) + xlim(-3, 3) +
  labs(
    x = "-GTEx slope",
    y = "Variant prediction") +
  facet_wrap(~tissue) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none")




## Create a heatmap plot
# full
#max_val <- max(sumstat$percentage, na.rm = TRUE)
max_val <- 100

heatmap <- ggplot(sumstat, aes(y = tissue, x = type, fill = percentage)) +
  geom_tile(color = "black") +
  scale_fill_gradientn(colors = brewer.pal(n = 9, name = "OrRd"), 
                      limits = c(0, max_val)) +
  labs(
    y = "Tissue",
    x = "Prediction",
    fill = "Concordance (%)") +
  coord_fixed() +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# filtered on brain
brain <- sumstat[sumstat$tissue %like% "Brain_", ]
max_b <- max(brain$percentage, na.rm = TRUE)

heatmap_b <- ggplot(brain, aes(y = type, x = tissue, fill = percentage)) +
  geom_tile(color = "black") +
  geom_text(aes(label = round(percentage, 1)), color = "white", size = 3) + 
  scale_fill_gradientn(colors = brewer.pal(n = 9, name = "OrRd"), 
                      limits = c(0, max_b)) +
  labs(
    x = "Tissue",
    y = "Prediction",
    fill = "Concordance (%)") +
  coord_fixed() +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# save plots
ggsave(paste0(plotpath, "SUSIE_finemapped_eQTLs_GTEx_v8_filter0.1_CONCORDANCE_ALL_12092025.pdf"), heatmap)
ggsave(paste0(plotpath, "SUSIE_finemapped_eQTLs_GTEx_v8_filter0.1_CONCORDANCE_BRAIN_12092025.pdf"), heatmap_b)
