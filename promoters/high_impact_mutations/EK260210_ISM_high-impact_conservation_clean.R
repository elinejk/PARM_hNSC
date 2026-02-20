library(dplyr)
library(tidyr)
library(data.table)
library(GenomicRanges)
library(rtracklayer)
library(ggplot2)


### PATH TO SAVE PLOTS ###
respath <- "/gpfs/work4/0/AdamsLab/Projects/sure/deeplearning/results/hNPC_TSS_ISM/conservation/"


### READ IN IN HIGH IMPACT MUTATIONS ###
him <- fread("/gpfs/work4/0/AdamsLab/Projects/sure/deeplearning/results/hNPC_TSS_ISM/ISM_nucleotides_delta0.5_ANNOTATED_EK250619.txt")
him$chr <- paste0("chr", him$chr)

# Prepare GRanges for high impact mutations
him_gr <- GRanges(
  seqnames = him$chr,
  ranges = IRanges(start = him$pos_corrected, width = 1),
  strand = him$strand
)



### GET RANDOM MUTATIONS ###
random_exist <- FALSE  # toggle to FALSE to generate new random mutations

if (random_exist == TRUE) {
  # Read in pre-existing random mutations
  rd_dt <- fread("/gpfs/work4/0/AdamsLab/Projects/sure/deeplearning/results/hNPC_TSS_ISM/EK260210_ISM_randomly_selected_promoter_nucleotides.txt")
} else {
  nsel <- round(nrow(him) / 30607)
  dtpath <- "/gpfs/work4/0/AdamsLab/Projects/sure/deeplearning/data/ISM_hNPC_TSS/LB20250306_ISM_results" 
  all_data <- list()
  folders <- list.dirs(dtpath, full.names = TRUE, recursive = TRUE)[-1]  # remove root
  
  set.seed(123)  # reproducibility
  
  # Loop through folders and files to select random mutations
  for (folder in folders) {
    files <- list.files(folder, pattern = "^mutagenesis_", full.names = TRUE)
    for (file in files) {
      dt <- fread(file)
      dt[, filename := basename(file)]
      dt_filtered <- dt[sample(nrow(dt), nsel), ]
      all_data[[length(all_data) + 1]] <- dt_filtered
      cat("Processed file:", file, "\n")
    }
  }
  
  rd_dt <- rbindlist(all_data)
  
  # Save random mutations for future use
  fwrite(rd_dt, "/gpfs/work4/0/AdamsLab/Projects/sure/deeplearning/results/hNPC_TSS_ISM/EK260210_ISM_randomly_selected_promoter_nucleotides.txt", sep = "\t", quote = FALSE)  # your path here
}


# Prepare GRanges for random mutations
rd_dt$pos_corrected <- ifelse(rd_dt$strand == "+", rd_dt$pos + 1, rd_dt$pos)

rd_gr <- GRanges(
  seqnames = rd_dt$chr,
  ranges = IRanges(start = rd_dt$pos_corrected, width = 1),
  strand = rd_dt$strand
)
rd_gr <- unique(rd_gr)



### FUNCITON TO ANNOTATE AND PLOT RESULTS ###
analyze_conservation <- function(impact_gr, random_gr, bw_path, metric_name, filter_positive = FALSE) {
  
  # Step 1: Combine positions for efficient import
  sub_him <- as.data.table(him_gr)[, .(chr = seqnames, pos_corrected = start, strand)]
  sub_rd <- as.data.table(rd_gr)[, .(chr = seqnames, pos_corrected = start, strand)]
  all_set <- rbind(sub_him, sub_rd)
  
  all_gr <- GRanges(seqnames = all_set$chr,
                    ranges = IRanges(start = all_set$pos_corrected, width = 1),
                    strand = all_set$strand)
  
  all_gr <- unique(all_gr)
  
  # Step 2: Import BigWig
  bw_file <- BigWigFile(bw_path)
  bw_gr <- import(bw_file, which = all_gr, format = "bigWig", as = "GRanges")
  
  # Step 3: Annotate high-impact
  him_gr$score <- NA
  ov_him <- findOverlaps(him_gr, bw_gr)
  him_gr$score[queryHits(ov_him)] <- mcols(bw_gr)$score[subjectHits(ov_him)]
  
  # Step 4: Annotate random
  rd_gr$score <- NA
  ov_rd <- findOverlaps(rd_gr, bw_gr)
  rd_gr$score[queryHits(ov_rd)] <- mcols(bw_gr)$score[subjectHits(ov_rd)]
  
  # Step 5: Combine into data.table
  sub_him <- as.data.table(him_gr)
  sub_him$type <- "high_impact"
  sub_rd <- as.data.table(rd_gr)
  sub_rd$type <- "random"
  all_set <- rbind(sub_him, sub_rd)
  
  # Step 6: Optional filter for positive scores (e.g., PhyloP)
  if(filter_positive) {
    all_set <- all_set[score > 0, ]
  }
  
  # Step 7: Summary statistics
  stats <- all_set %>%
    group_by(type) %>%
    summarize(mean_score = mean(score, na.rm = TRUE),
              median_score = median(score, na.rm = TRUE),
              .groups = "drop")
  print(stats)
  
  # Step 8: Histogram
  hist_plot <- ggplot(all_set, aes(x = score, fill = type)) +
    geom_histogram(aes(y = after_stat(c(count[group==1]/sum(count[group==1]), count[group==2]/sum(count[group==2]))*100)),
                   position='dodge', binwidth = 0.05) +
    scale_fill_manual(values=c("#A6CEE3", "#BBBBBB")) +
    facet_wrap(~ type, ncol = 1) +
    labs(y = "Percentage", x = paste0(metric_name, " score")) +
    theme_bw() +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())
  
  ggsave(paste0(respath, metric_name, "_distplot.pdf"), hist_plot)
  
  # Step 9: Violin plot
  violin_plot <- ggplot(all_set, aes(y = score, x = type, fill = type)) +
    geom_violin(trim=FALSE) +
    geom_boxplot(width = 0.1, fill = "white") +
    scale_fill_manual(values = c("#A6CEE3", "#BBBBBB")) +
    theme_classic()
  
  ggsave(paste0(respath, metric_name, "_violin.pdf"), violin_plot)
  
  # Step 10: Wilcoxon test
  test <- wilcox.test(score ~ type, data = all_set)
  print(test)
  
  return(all_set)
}


### PHASTCONS ###
all_set_phast <- analyze_conservation(him_gr, rd_gr, 
                                      bw_path = "/gpfs/work4/0/AdamsLab/Projects/sure/deeplearning/data/hg19.100way.phastCons.bw",
                                      metric_name = "phastCons",
                                      filter_positive = FALSE)  


### PHYLOP ###
all_set_phylop <- analyze_conservation(him_gr, rd_gr, 
                                       bw_path = "/gpfs/work4/0/AdamsLab/Projects/sure/deeplearning/data/hg19.100way.phyloP100way.bw", 
                                       metric_name = "phyloP",
                                       filter_positive = FALSE) 

