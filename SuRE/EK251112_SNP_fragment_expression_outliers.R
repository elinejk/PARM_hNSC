library(data.table)
library(tidyverse)
library(ggplot2)

# load file and rename columns
emvar_results <- fread("/DATA/usr/e.koornstra/projects/PARM/02_PARM_RESULTS/02_SNPs/03_SuRE_hNSC_raQTLs/EK250312_freeze7_hnsc_raqtls_hNPC_TSS.txt")

names(emvar_results) <- c("sequence", "header", "prediction_hNPC_TSS0", "prediction_hNPC_TSS1", 
                          "prediction_hNPC_TSS2", "prediction_hNPC_TSS3", "prediction_hNPC_TSS4")

# get the average expression across the five folds
emvar_results$prediction_hNPC_TSS <- rowMeans(subset(emvar_results, select = c(prediction_hNPC_TSS0, prediction_hNPC_TSS1, 
                                                             prediction_hNPC_TSS2, prediction_hNPC_TSS3, 
                                                             prediction_hNPC_TSS4)))

# get the expression merged for the plus and minus strands
parm <- emvar_results %>%
  separate(header, into = c("SNP", "allele", "strand", "coord1", "coord2"), sep = "_") %>%
  mutate(coords = paste(coord1, coord2, sep = "_")) %>%
  select(SNP, allele, strand, coords, prediction_hNPC_TSS)

avg_expression <- parm %>%
  group_by(SNP, allele, coords) %>%
  summarise(mean_expr = mean(prediction_hNPC_TSS), .groups = "drop")

# determine if any of the coordinates is an outlier when it comes to expression
avg_expression <- avg_expression %>%
  group_by(SNP, allele) %>%
  mutate(zscore = (mean_expr - mean(mean_expr)) / sd(mean_expr),
         outlier = abs(zscore) > 2) %>%  # threshold to define outliers
  ungroup()

avg_expression %>% filter(outlier)

# summary of outlier coordinates
coord_summary <- avg_expression %>%
  group_by(coords) %>%
  summarise(
    n_total = n(),                            # total SNP × allele combinations tested
    n_outlier = sum(outlier, na.rm = TRUE),   # how many times this coordinate was outlier
    prop_outlier = n_outlier / n_total,       # proportion
    mean_abs_z = mean(abs(zscore), na.rm = TRUE) # how "extreme" it tends to be
  ) %>%
  arrange(desc(prop_outlier))

# visualize z-score distributions
coord_order <- avg_expression %>%
  group_by(coords) %>%
  summarise(med_abs_z = median(abs(zscore), na.rm = TRUE)) %>%
  arrange(desc(med_abs_z)) %>%
  pull(coords)

avg_expression$coords <- factor(avg_expression$coords, levels = coord_order)

ggplot(avg_expression, aes(x = coords, y = zscore)) +
  geom_violin(fill = "steelblue", alpha = 0.7, trim = FALSE) +
  geom_boxplot(width = 0.1, outlier.shape = NA, color = "black") +
  theme_bw() +
  labs(title = "Distribution of z-scores per coordinate (all alleles)",
       x = "Coordinate", y = "Z-score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggplot(avg_expression, aes(x = coords, y = zscore, fill = allele)) +
  geom_violin(alpha = 0.7, trim = FALSE, position = position_dodge(width = 0.8)) +
  geom_boxplot(width = 0.1, outlier.shape = NA, color = "black",
               position = position_dodge(width = 0.8)) +
  scale_fill_manual(values = c("REF" = "skyblue", "ALT" = "salmon")) +
  theme_bw() +
  labs(title = "Z-score distributions per coordinate, split by allele",
       x = "Coordinate", y = "Z-score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


# plot the expression levels for the 10 SNPs with the strongest outliers
top_snps <- avg_expression %>%
  group_by(SNP) %>%
  summarise(max_abs_z = max(abs(zscore), na.rm = TRUE)) %>%
  arrange(desc(max_abs_z)) %>%
  slice_head(n = 10) %>%
  pull(SNP)

top_expr <- avg_expression %>%
  filter(SNP %in% top_snps)

ggplot(top_expr, aes(x = SNP, y = mean_expr, color = allele)) +
  geom_jitter() +
  scale_color_manual(values = c("REF" = "skyblue", "ALT" = "salmon")) +
  theme_bw() +
  labs(title = "Expression levels for top 10 SNPs with strongest outliers",
       x = "Coordinate", y = "Mean expression") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))




