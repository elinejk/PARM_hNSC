library(data.table)
library(tidyverse)
library(ggpubr)
library(GGally)


## SET UP THE FILES ##
# Set paths four chromosomes
#basepath <- "V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/04_SNP_level/02_SuRE_fourchr/"
#TSS <- "EK250226_fourchr_TSS_combined-spacing_processed.txt"
#TSSenh <- "EK250226_fourchr_TSS_EnhA_combined-spacing_processed.txt"

#outname <- "EK251020/EK251020_fourchr_"


# paths for emVars
basepath <- "V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/04_SNP_level/03_SuRE_hNSC_raQTLs/"
TSS <- "EK250313_freeze7_hnsc_raqtls_TSS_combined-spacing_processed.txt"
TSSenh <- "EK250313_freeze7_hnsc_raqtls_TSS_EnhA_combined-spacing_processed.txt"

outname <- "EK251020/EK251020_all_emVars_"



# indicate the columns you want to plot
plotcols <- c("TSS_300bp", "TSS_150bp", "TSS_50bp",
              "TSS_EnhA_300bp", "TSS_EnhA_150bp", "TSS_EnhA_50bp", "log2_SuRE")




## FUNCTIONS ##
# CORRELATION AND BARGRAPH
cor_plot <- function(dataset, title) {
  # prepare the file for the plot
  x <- select(dataset, all_of(plotcols))
  x <- x[!x$log2_SuRE == "Inf" & !x$log2_SuRE == "-Inf" & !is.na(x$log2_SuRE), ] 
  
  cov_matrix <- x %>% cor()
  cov_tibble <- cov_matrix %>% 
    as_tibble(rownames = 'var_a') %>%
    pivot_longer(-var_a, names_to = "var_b", values_to = "correlation")
  
  var_names <- unique(cov_tibble$var_a)
  cov_tibble_factored <- cov_tibble %>%
    mutate(
      var_a = factor(var_a, levels = var_names),
      var_b = factor(var_b, levels = var_names)) 
  
  
  ## BAR PLOT ##
  bar_data <- cov_tibble %>%
    filter(var_b == "log2_SuRE" & var_a != "log2_SuRE") %>%
    select(var_a, correlation) %>%
    arrange(correlation)
  
  bar_data <- bar_data %>%
    mutate(var_a = factor(var_a, levels = bar_data$var_a))
  
  # plot  
  cor_barplot <- ggplot(bar_data, aes(x = correlation, y = var_a, fill = var_a)) +
    geom_col(position = position_dodge(width = 0.7), width = 0.6) +
    scale_fill_manual(values = c("#DADADA", "#DADADA", "#DADADA", "#636363", "#636363", "#636363")) +
    xlim(0,0.5) +
    labs(x = "Pearson Correlation", y = "Prediction model") +
    theme_bw()
  
  # save bar plot
  ggsave(paste0(basepath, "plots/", outname, "correlation-barplot_", title, ".pdf"), cor_barplot)
  
}


# SCATTER PLOTS
mplot <- function(dataset, desc, delta) {
  a <- dataset
  
  # Prepare filtered files
  tmp1 <- a[a$TSS_300bp > delta | a$TSS_300bp < -delta, ]
  tmp2 <- a[a$TSS_50bp > delta | a$TSS_50bp < -delta, ]
  tmp3 <- a[a$TSS_150bp > delta | a$TSS_150bp < -delta, ]
  tmp4 <- a[a$TSS_EnhA_300bp > delta | a$TSS_EnhA_300bp < -delta, ]
  tmp5 <- a[a$TSS_EnhA_50bp > delta | a$TSS_EnhA_50bp < -delta, ]
  tmp6 <- a[a$TSS_EnhA_150bp > delta | a$TSS_EnhA_150bp < -delta, ]
  
  # Get global axis limits
  x_all <- c(tmp1$log2_SuRE, tmp2$log2_SuRE, tmp3$log2_SuRE,
             tmp4$log2_SuRE, tmp5$log2_SuRE, tmp6$log2_SuRE)
  y_all <- c(tmp4$TSS_EnhA_300bp , tmp6$TSS_EnhA_150bp, tmp5$TSS_EnhA_50bp,
             tmp1$TSS_300bp , tmp3$TSS_150bp, tmp2$TSS_50bp)
  
  xlim_all <- range(x_all[is.finite(x_all)])
  ylim_all <- range(y_all[is.finite(y_all)])
  
  
  # centered, TSS model
  tmp1$SuRE_status <- factor(tmp1$SuRE_status, levels = c("no emVar", "emVar"))
  tmp1 <- tmp1 %>% arrange(SuRE_status)
  print(table(tmp1$SuRE_status))
  cplot <- ggplot(tmp1, aes(x=log2_SuRE, y=TSS_300bp)) +
    geom_point(aes(color=SuRE_status)) +
    scale_color_manual("SuRE_status", 
                       values=c("emVar" ="#1F78b4","no emVar"= "#CECECE")) +
    geom_smooth(method = "lm", se=FALSE, color = "black") +
    stat_cor(label.y = 1.5, label.x = -7, aes(label = ..r.label..)) +
    labs(y ="PARM prediction TSS", x = "SuRE log2(REF/ALT)", title="centered") + 
    coord_cartesian(xlim = xlim_all, ylim = ylim_all) + theme_bw()
  
  # 50bp spaced, TSS model
  tmp2$SuRE_status <- factor(tmp2$SuRE_status, levels = c("no emVar", "emVar"))
  tmp2 <- tmp2 %>% arrange(SuRE_status)
  print(table(tmp2$SuRE_status))
  splot <- ggplot(tmp2, aes(x=log2_SuRE, y=TSS_50bp)) +
    geom_point(aes(color=SuRE_status)) +
    scale_color_manual("SuRE_status", 
                       values=c("emVar" ="#1F78b4","no emVar"= "#CECECE")) +
    geom_smooth(method = "lm", se=FALSE, color = "black") +
    stat_cor(label.y = 1.5, label.x = -7, aes(label = ..r.label..)) +
    labs(y ="PARM prediction TSS", x = "SuRE log2(REF/ALT)", title="spaced 50bp") + 
    coord_cartesian(xlim = xlim_all, ylim = ylim_all) + theme_bw()
  
  # 150bp spaced, TSS model
  tmp3$SuRE_status <- factor(tmp3$SuRE_status, levels = c("no emVar", "emVar"))
  tmp3 <- tmp3 %>% arrange(SuRE_status)
  print(table(tmp3$SuRE_status))
  ssplot <- ggplot(tmp3, aes(x=log2_SuRE, y=TSS_150bp)) +
    geom_point(aes(color=SuRE_status)) +
    scale_color_manual("SuRE_status", 
                       values=c("emVar" ="#1F78b4","no emVar"= "#CECECE")) +
    geom_smooth(method = "lm", se=FALSE, color = "black") +
    stat_cor(label.y = 1.5, label.x = -7, aes(label = ..r.label..)) +
    labs(y ="PARM prediction TSS", x = "SuRE log2(REF/ALT)", title="spaced 150bp") + 
    coord_cartesian(xlim = xlim_all, ylim = ylim_all) + theme_bw()
  
  # centered, TSS Enh model
  tmp4$SuRE_status <- factor(tmp4$SuRE_status, levels = c("no emVar", "emVar"))
  tmp4 <- tmp4 %>% arrange(SuRE_status)
  print(table(tmp4$SuRE_status))
  cplot2 <- ggplot(tmp4, aes(x=log2_SuRE, y=TSS_EnhA_300bp)) +
    geom_point(aes(color=SuRE_status)) +
    scale_color_manual("SuRE_status", 
                       values=c("emVar" ="#1F78b4","no emVar"= "#CECECE")) +
    geom_smooth(method = "lm", se=FALSE, color = "black") +
    stat_cor(label.y = 1.5, label.x = -7, aes(label = ..r.label..)) +
    labs(y ="PARM prediction TSS EnhA", x = "SuRE log2(REF/ALT)", title="centered") + 
    coord_cartesian(xlim = xlim_all, ylim = ylim_all) + theme_bw()
  
  # 50bp spaced, TSS Enh model
  tmp5$SuRE_status <- factor(tmp5$SuRE_status, levels = c("no emVar", "emVar"))
  tmp5 <- tmp5 %>% arrange(SuRE_status)
  print(table(tmp5$SuRE_status))
  splot2 <- ggplot(tmp5, aes(x=log2_SuRE, y=TSS_EnhA_50bp)) +
    geom_point(aes(color=SuRE_status)) +
    scale_color_manual("SuRE_status", 
                       values=c("emVar" ="#1F78b4","no emVar"= "#CECECE")) +
    geom_smooth(method = "lm", se=FALSE, color = "black") +
    stat_cor(label.y = 1.5, label.x = -7, aes(label = ..r.label..)) +
    labs(y ="PARM prediction TSS EnhA", x = "SuRE log2(REF/ALT)", title="spaced 50bp") + 
    coord_cartesian(xlim = xlim_all, ylim = ylim_all) + theme_bw()
  
  # 150bp spaced, TSS Enh model
  tmp6$SuRE_status <- factor(tmp6$SuRE_status, levels = c("no emVar", "emVar"))
  tmp6 <- tmp6 %>% arrange(SuRE_status)
  print(table(tmp6$SuRE_status))
  ssplot2 <- ggplot(tmp6, aes(x=log2_SuRE, y=TSS_EnhA_150bp)) +
    geom_point(aes(color=SuRE_status)) +
    scale_color_manual("SuRE_status", 
                       values=c("emVar" ="#1F78b4","no emVar"= "#CECECE")) +
    geom_smooth(method = "lm", se=FALSE, color = "black") +
    stat_cor(label.y = 1.5, label.x = -7, aes(label = ..r.label..)) +
    labs(y ="PARM prediction TSS EnhA", x = "SuRE log2(REF/ALT)", title="spaced 150bp") + 
    coord_cartesian(xlim = xlim_all, ylim = ylim_all) + theme_bw()
  
  
  # combined plot
  plot_all <- ggarrange(cplot, ssplot, splot, cplot2, ssplot2, splot2, ncol = 3, nrow =2, align = "hv",
                        common.legend = TRUE, legend="bottom")
  ggsave(paste0(basepath, "plots/", outname, desc, "_", delta, ".pdf"), plot_all, unit="mm", width = 300, height = 200)  
}


## PREPARE THE FILE ##
# merge the TSS and TSS EnhA model results
tssm <- fread(paste0(basepath, TSS))
tssm$log2sure <- log2(tssm$hNPC.cDNA.ref.mean / tssm$hNPC.cDNA.alt.mean)
cols <- c("SNP_ID", "log2sure",
          "delta_hNPC_TSS_centered", "delta_hNPC_TSS_spaced_150bp", "delta_hNPC_TSS_spaced_50bp",
          "E009_promoter", "E009_enhancer", "conc", "NPC_broadpeak_DHS")
tssm <- select(tssm, all_of(cols))

enhm <- fread(paste0(basepath, TSSenh))
colss <- c("SNP_ID", "delta_hNPC_TSS_Enh_centered", "delta_hNPC_TSS_Enh_spaced_150bp", "delta_hNPC_TSS_Enh_spaced_50bp")
enhm <- select(enhm, all_of(colss))

parm <- merge(tssm, enhm, by = "SNP_ID")

# change column names
oldcols <- c("delta_hNPC_TSS_centered", "delta_hNPC_TSS_spaced_150bp", "delta_hNPC_TSS_spaced_50bp",
             "delta_hNPC_TSS_Enh_centered", "delta_hNPC_TSS_Enh_spaced_150bp", "delta_hNPC_TSS_Enh_spaced_50bp",
             "log2sure")

setnames(parm, old = oldcols, new = plotcols)

# annotate with SuRE status
emVar <- fread("V:/ddata/CELB/poot/Eline Koornstra/SuRE_hNSC_project/emVars/freeze7/hnsc_no_downsampling_snp-permutation_freeze7_wilc-raqtls_04042024.txt")

parm <- parm %>%
  mutate(SuRE_status = ifelse(parm$SNP_ID %in% emVar$SNP_ID, "emVar", "no emVar"))
parm$SuRE_status <- factor(parm$SuRE_status, levels = c("no emVar", "emVar"))



## MAKE CORRELATION PLOTS ##
cor_plot(parm, "allsnps")
#cor_plot(parm_emvar, "emVar")

mplot(parm, "allsnps", 0.1)
mplot(parm, "allsnps", 0.5)






