# Load required libraries
library(data.table)
library(tidyverse) # includes dplyr, tibble, readr, ggplot2
library(RColorBrewer) # for colors
library(scales)


## SETTINGS ##
# Output directory
fig.output.dir <- "V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/05_validation_library/measurement_plots/"  # Include "/" at the end if needed

# Load data
data <- fread("V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/05_validation_library/NK20241211_ValidationLibrary_MutationScores_6_Cell_Lines_PC_1.txt")  # Specify path to your input data file

data <- data[data$cell == "hNPC", ] # subset for hNPC


tss_info <- fread("V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/05_validation_library/EK250812_PARM_validation_library_coordinates.bed") 
tss_info <- select(tss_info, c("prom", "TSS"))

data <- data %>%
  left_join(tss_info, by = "prom")

# Set up dated output directory
date <- gsub("-", "", as.character(Sys.Date()))
fig.output.dir.date <- paste0(fig.output.dir, "/", date, "/")
dir.create(fig.output.dir.date, showWarnings = FALSE, recursive = TRUE)


## MAKE THE HEATMAPS ##
# Compute relative position, no need to take strand into account due to original file format
data <- data %>%
  group_by(prom) %>%
  mutate(rel_pos = mut_po - max(mut_po) + 9) %>%
  ungroup() %>%
  as.data.table()


# Filter out wildtype rows if still present
data_mut <- data %>% filter(seq_type != "WT")

# Loop through promoters
promoters <- unique(data_mut$prom)

for (promoter in promoters) {
  message("Plotting promoter: ", promoter)
  
  # Subset data for this promoter
  data_promoter <- data_mut %>% filter(prom == promoter)
  
  # Reference sequence
  ref_band <- data_promoter %>%
    distinct(rel_pos, ref) %>%
    mutate(alt = "ref", mutation_score = NA)
  
  # Pivot data for heatmap
  heatmap_data <- dcast(data_promoter, rel_pos ~ alt, value.var = "mutation_score") %>%
    mutate(average = rowMeans(select(., A, C, G, T), na.rm = TRUE))
  
  # Melt for ggplot
  heatmap_long <- melt(heatmap_data, id.vars = "rel_pos", variable.name = "alt", value.name = "mutation_score")
  heatmap_long <- bind_rows(heatmap_long, ref_band)

  
  # Order bases
  base_order <- c("T", "G", "C", "A", "average", "ref")
  
  # Plot
  max_abs <- max(abs(heatmap_long$mutation_score), na.rm = TRUE)
  
  
  p <- ggplot(heatmap_long, aes(x = factor(alt, levels = base_order), y = factor(rel_pos), fill = mutation_score)) +
    geom_tile(alpha = 1) +
    geom_text(data = filter(heatmap_long, alt == "ref"),
              aes(x = factor(alt, levels = base_order), y = factor(rel_pos), label = ref),
              color = "black", size = 3.5) +
    scale_fill_gradientn(colours = brewer.pal(11, "RdBu"),
                         limits = c(-max_abs, max_abs),
                         values = scales::rescale(c(-max_abs, 0, max_abs)),
                         na.value = "#F2F3F4") +
    labs(title = promoter, x = NULL, y = "Relative position to TSS", fill = "Mutation Score\n(REF - ALT)") +
    scale_y_discrete(breaks = c("-150", "-100", "-50", "0")) +
    theme_minimal(base_size = 13) +
    theme(
      axis.text.x = element_text(hjust = 0.5, color = "black"),
      axis.text.y = element_text(size = 12, color = "black"),
      panel.grid.major.x = element_line(linewidth = 0.5, color = "black"),
      plot.title = element_text(hjust = 0.5, size = 16),
      panel.background = element_rect(fill = "white", color = NA)) +
    geom_segment(aes(y = 196, yend = length(unique(alt)) - 5, x = 4.5, xend = 4.5),
                 inherit.aes = FALSE, color = "black", linewidth = 1) +
    coord_flip()
  
  print(p)
  
  
  # Settings for saving
  n_alts <- length(base_order) 
  n_rel_pos <- length(unique(heatmap_long$rel_pos))
  
  tile_width_mm <- 3.34
  tile_height_mm <- 10.668
  
  plot_width <- tile_width_mm * n_rel_pos
  plot_height <- tile_height_mm * n_alts
  
  
  # Save
  ggsave(
    filename = paste0(fig.output.dir.date, "heatmap_", promoter, ".pdf"),
    plot = p,
    width = plot_width,
    height = plot_height,
    units = "mm",
    dpi = 300, limitsize=FALSE
  )
}
