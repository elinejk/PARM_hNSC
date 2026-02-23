library(data.table)
library(dplyr)
library(ggplot2)
library(tidyr)

## SET UP THE FILES WITH THE FOUR CHROMOSOMES ##
# Set paths four chromosomes
basepath <- "V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/04_SNP_level/02_SuRE_fourchr/"
TSS <- "EK250226_fourchr_TSS_combined-spacing_processed.txt"
TSSenh <- "EK250226_fourchr_TSS_EnhA_combined-spacing_processed.txt"

outname <- "EK251020/EK251106_fourchr_"

## READ IN THE DATA ##
# merge results
tssm <- fread(paste0(basepath, TSS))
tssm$log2sure <- log2(tssm$hNPC.cDNA.ref.mean / tssm$hNPC.cDNA.alt.mean)
cols <- c("SNP_ID", "log2sure", "delta_hNPC_TSS_centered", "delta_hNPC_TSS_spaced_150bp", "delta_hNPC_TSS_spaced_50bp")
tssm <- select(tssm, all_of(cols))

enhm <- fread(paste0(basepath, TSSenh))
colss <- c("SNP_ID", "delta_hNPC_TSS_Enh_centered", "delta_hNPC_TSS_Enh_spaced_150bp", "delta_hNPC_TSS_Enh_spaced_50bp")
enhm <- select(enhm, all_of(colss))

parm <- merge(tssm, enhm, by = "SNP_ID")

# change column names
oldcols <- c("delta_hNPC_TSS_centered", "delta_hNPC_TSS_spaced_150bp", "delta_hNPC_TSS_spaced_50bp",
             "delta_hNPC_TSS_Enh_centered", "delta_hNPC_TSS_Enh_spaced_150bp", "delta_hNPC_TSS_Enh_spaced_50bp",
             "log2sure")
plotcols <- c("TSS_300bp", "TSS_150bp", "TSS_50bp",
              "TSS_EnhA_300bp", "TSS_EnhA_150bp", "TSS_EnhA_50bp", "log2_SuRE")

setnames(parm, old = oldcols, new = plotcols)


## GET THE CORRELATIONS ##
# Define column names
predict_cols <- c("TSS_300bp", "TSS_150bp", "TSS_50bp",
                   "TSS_EnhA_300bp", "TSS_EnhA_150bp", "TSS_EnhA_50bp")
measured_col <- "log2_SuRE"

# Define cutoffs
cutoffs <- seq(0, 1, by = 0.01)

# Dataframe to save the results
results <- data.frame()

# Convert Inf values to NA
parm$log2_SuRE[is.infinite(parm$log2_SuRE)] <- NA

# Loop through prediction columns and cutoffs
for (col in predict_cols) {
  for (cutoff in cutoffs) {
    # Filter based on absolute predicted value
    filtered <- parm %>% 
      dplyr::filter(abs(.data[[col]]) >= cutoff)
    
    # Compute correlation only if at least 2 points remain
    if (nrow(filtered) > 1) {
      corr <- cor(filtered[[col]], filtered[[measured_col]], method = "pearson", use = "complete.obs")
    } else {
      corr <- NA
    }
    
    # Save results
    results <- rbind(results, data.frame(
      predicted_col = col,
      cutoff = cutoff,
      correlation = corr
    ))
  }
}

# structure results
results$predicted_col <- factor(results$predicted_col, levels = predict_cols)

# Colorblind-friendly palette
color_palette <- c(
  "#E69F00", # orange
  "#56B4E9", # sky blue
  "#009E73", # bluish green
  "#F0E442", # yellow
  "#0072B2", # blue
  "#D55E00"  # vermillion
  )

# Plot the results
corplot <- ggplot(results, aes(x = cutoff, y = correlation, color = predicted_col)) +
  geom_line(linewidth = 1) +
  theme_bw(base_size = 14) +
  geom_vline(xintercept = 0.1, linetype = "dashed") +
  geom_vline(xintercept = 0.5, linetype = "dashed") +
  #geom_hline(yintercept = 0.5, linetype = "dashed") +
  scale_color_manual(values = color_palette) +
  labs(
    title = "Pearson Correlation vs. Absolute Value Cutoff",
    x = "Absolute Value Cutoff",
    y = "Pearson Correlation",
    color = "Prediction model") +
  theme(legend.position = "right",
        panel.grid.minor = element_blank())


ggsave(paste0(basepath, "plots/", outname, "all_cutoff_correlations.pdf"),
       corplot, width = 6.58, height = 4.47)
