library(data.table)
library(tidyverse)
library(psych)

args = commandArgs(trailingOnly=TRUE)

# paths and arguments
processedpath <- args[1]
dag <- args[2]
model1 <- args[3]
model2 <- args[4]

outpath <- args[5]
outname <- args[6]



## IF WANTED COMBINE THE RESULTS FROM TWO MODELS

# read files and merge
m1 <- fread(paste0(processedpath, dag, "_", model1, "_combined-spacing_processed.txt"))
m2 <- fread(paste0(processedpath, dag, "_", model2, "_combined-spacing_processed.txt"))

# merge with other model
if (model2 == "TSS") {
  cols <- c("SNP_ID", "delta_hNPC_TSS_spaced_50bp", "delta_hNPC_TSS_spaced_150bp", "delta_hNPC_TSS_centered")
  
} else if (model2 == "TSS_EnhA") {
  cols <- c("SNP_ID", "delta_hNPC_TSS_Enh_spaced_50bp", "delta_hNPC_TSS_Enh_spaced_150bp", "delta_hNPC_TSS_Enh_centered")
  
} else if (model2 == "TSS_old") {
  cols <- c("SNP_ID", "delta_hNPC_TSS_old_spaced_50bp", "delta_hNPC_TSS_old_spaced_150bp", "delta_hNPC_TSS_old_centered")
  
}

m2 <- select(m2, all_of(cols))

a <- merge(m1, m2, by="SNP_ID")


# add the log for the SURE data
a$hNSC_log2fc <- log2(a$hNPC.cDNA.ref.mean / a$hNPC.cDNA.alt.mean)
df <- a[!a$hNSC_log2fc == "-Inf", ]
df <- df[!df$hNSC_log2fc == "Inf", ]
df <- df[!is.na(df$hNSC_log2fc), ]


# annotate with SuRE status
raqtl <- fread("/DATA/usr/e.koornstra/resources/SuRE/hnsc_no_downsampling_snp-permutation_freeze7_wilc-raqtls_04042024.txt")
control <- fread("/DATA/usr/e.koornstra/resources/SuRE/hnsc_no_downsampling_snp-permutation_freeze7_controls_04042024.txt")


df <- df %>%
  mutate(SuRE_status = ifelse(df$SNP_ID %in% raqtl$SNP_ID, 1, ifelse(df$SNP_ID %in% control$SNP_ID, 2, 3)))

df$SuRE_status <- as.integer(df$SuRE_status)


# start making the plot
#figcol <- c("delta_hNPC_TSS_Enh_50bp", "delta_hNPC_TSS_Enh_150bp", "delta_hNPC_TSS_Enh_300bp", "hNSC_log2fc")
figcol <- c("delta_hNPC_TSS_spaced_50bp", "delta_hNPC_TSS_spaced_150bp", "delta_hNPC_TSS_centered", 
            "delta_hNPC_TSS_Enh_spaced_50bp", "delta_hNPC_TSS_Enh_spaced_150bp", "delta_hNPC_TSS_Enh_centered", 
            "hNSC_log2fc")

## subset the file on raQTL, control or other first if wanted
#df <- df[df$SuRE_status == 1, ]
#df <- df[df$SuRE_status == 2, ]
#df <- df[df$SuRE_status == 3, ]


### get subfiles
df$conc_int <- as.character(df$conc)
df$conc_int <- as.integer(factor(df$conc_int))

prom <- df[df$E009_promoter == "1", ]
enh <- df[df$E009_enhancer == "1", ]

tfbs <- df[!df$conc == "no match", ]
co <- df[df$conc == "conc", ]

dhs <- df[df$NPC_broadpeak_DHS == "1", ]


### plots with histogram
pdf(file=paste0(outpath, outname), width = 10, height = 10)

pairs.panels(df[,..figcol], 
             method = "pearson", # correlation method
             hist.col = "#00AFBB",
             density = TRUE,  # show density plots
             ellipses = FALSE, # show correlation ellipses
             lm = TRUE, # should the correlation be a straight line
             pch = 20,
             #bg = c("#00AFBB", "#E7B800", "#FC4E07")[df$SuRE_status], # to change the colors needs pch 21
             main="PARM and SuRE correlation"
)

### broadpeak DHS
pairs.panels(dhs[,..figcol], 
             method = "pearson", # correlation method
             hist.col = "#00AFBB",
             density = TRUE,  # show density plots
             ellipses = FALSE, # show correlation ellipses
             lm = TRUE, # should the correlation be a straight line
             pch = 20,
             #bg = c("#00AFBB", "#E7B800", "#FC4E07")[df$SuRE_status], # to change the colors needs pch 21
             main="PARM and SuRE correlation, NPC broadpeak DHS"
)

### enhancers and promoters
pairs.panels(prom[,..figcol], 
             method = "pearson", # correlation method
             hist.col = "#00AFBB",
             density = TRUE,  # show density plots
             ellipses = FALSE, # show correlation ellipses
             lm = TRUE, # should the correlation be a straight line
             pch = 20,
             #bg = c("#00AFBB", "#E7B800", "#FC4E07")[df$SuRE_status], # to change the colors needs pch 21
             main="PARM and SuRE correlation, E009 promoter"
)


pairs.panels(enh[,..figcol], 
             method = "pearson", # correlation method
             hist.col = "#00AFBB",
             density = TRUE,  # show density plots
             ellipses = FALSE, # show correlation ellipses
             lm = TRUE, # should the correlation be a straight line
             pch = 20,
             #bg = c("#00AFBB", "#E7B800", "#FC4E07")[df$SuRE_status], # to change the colors needs pch 21
             main="PARM and SuRE correlation, E009 enhancer"
)


### filtered on TFBS concordant SNPs
pairs.panels(tfbs[,..figcol], 
             method = "pearson", # correlation method
             hist.col = "#00AFBB",
             density = TRUE,  # show density plots
             ellipses = FALSE, # show correlation ellipses
             lm = TRUE, # should the correlation be a straight line
             pch = 20,
             #bg = c("#00AFBB", "#E7B800", "#FC4E07")[df$SuRE_status], # to change the colors needs pch 21
             main="PARM and SuRE correlation, TFBS overlap"
)


pairs.panels(co[,..figcol], 
             method = "pearson", # correlation method
             hist.col = "#00AFBB",
             density = TRUE,  # show density plots
             ellipses = FALSE, # show correlation ellipses
             lm = TRUE, # should the correlation be a straight line
             pch = 20,
             #bg = c("#00AFBB", "#E7B800", "#FC4E07")[df$SuRE_status], # to change the colors needs pch 21
             main="PARM and SuRE correlation, TF concordant"
)


## finish saving
dev.off()




### SIMPLE GGPLOT CORRELATION 
# centered, TSS model
#tmp <- co[co$delta_hNPC_TSS_300bp > 0.1 | co$delta_hNPC_TSS_300bp < -0.1, ]
#tmp$SuRE_status <- as.factor(tmp$SuRE_status)
#print(table(tmp$SuRE_status))
#cplot <- ggplot(tmp, aes(x=hNSC_log2fc, y=delta_hNPC_TSS_300bp)) +
#  geom_point(aes(color=SuRE_status), alpha=0.5) +
#  scale_color_manual("SuRE_status",
#                     values=c("1" ="#00AFBB","2"= "#E7B800","3"= "#FC4E07"),
#                     labels = c("raQTL", "control SNP", "neither")) +
#  geom_smooth(method = "lm", se=FALSE, color = "black") +
#  stat_cor(label.y = 2,aes(label = ..r.label..)) +
#  labs(y ="PARM prediction TSS old", x = "SuRE log2(REF/ALT)", title="centered, delta0.1, conc TFBS") + theme_bw()

# 50bp spaced, TSS model
#tmp <- co[co$delta_hNPC_TSS_50bp > 0.1 | co$delta_hNPC_TSS_50bp < -0.1, ]
#tmp$SuRE_status <- as.factor(tmp$SuRE_status)
#print(table(tmp$SuRE_status))
#splot <- ggplot(tmp, aes(x=hNSC_log2fc, y=delta_hNPC_TSS_50bp)) +
#  geom_point(aes(color=SuRE_status), alpha=0.5) +
#  scale_color_manual("SuRE_status",
#                     #                     values=c("1" ="#00AFBB","2"= "#E7B800","3"= "#FC4E07"),
#                     labels = c("raQTL", "control SNP", "neither")) +
#  geom_smooth(method = "lm", se=FALSE, color = "black") +
#  stat_cor(label.y = 2,aes(label = ..r.label..)) +
#  labs(y ="PARM prediction TSS old", x = "SuRE log2(REF/ALT)", title="spaced 50bp, delta0.1, conc TFBS") + theme_bw()

# 150bp spaced, TSS model
#tmp <- co[co$delta_hNPC_TSS_150bp > 0.1 | co$delta_hNPC_TSS_150bp < -0.1, ]
#tmp$SuRE_status <- as.factor(tmp$SuRE_status)
#print(table(tmp$SuRE_status))
#ssplot <- ggplot(tmp, aes(x=hNSC_log2fc, y=delta_hNPC_TSS_150bp)) +
#  geom_point(aes(color=SuRE_status), alpha=0.5) +
#  scale_color_manual("SuRE_status",
#                     values=c("1" ="#00AFBB","2"= "#E7B800","3"= "#FC4E07"),
#                     labels = c("raQTL", "control SNP", "neither")) +
#  geom_smooth(method = "lm", se=FALSE, color = "black") +
#  stat_cor(label.y = 2,aes(label = ..r.label..)) +
#  labs(y ="PARM prediction TSS old", x = "SuRE log2(REF/ALT)", title="spaced 150bp, delta0.1, conc TFBS") + theme_bw()

# centered, TSS Enh model
#tmp <- co[co$delta_hNPC_TSS_Enh_300bp > 0.1 | co$delta_hNPC_TSS_Enh_300bp < -0.1, ]
#tmp$SuRE_status <- as.factor(tmp$SuRE_status)
#print(table(tmp$SuRE_status))
#cplot2 <- ggplot(tmp, aes(x=hNSC_log2fc, y=delta_hNPC_TSS_Enh_300bp)) +
#  geom_point(aes(color=SuRE_status), alpha=0.5) +
#  scale_color_manual("SuRE_status",
#                     values=c("1" ="#00AFBB","2"= "#E7B800","3"= "#FC4E07"),
#                     labels = c("raQTL", "control SNP", "neither")) +
#  geom_smooth(method = "lm", se=FALSE, color = "black") +
#  stat_cor(label.y = 2,aes(label = ..r.label..)) +
#  labs(y ="PARM prediction TSS Enh", x = "SuRE log2(REF/ALT)", title="centered, delta0.1, conc TFBS") + theme_bw()

# 50bp spaced, TSS Enh model
#tmp <- co[co$delta_hNPC_TSS_Enh_50bp > 0.1 | co$delta_hNPC_TSS_Enh_50bp < -0.1, ]
#tmp$SuRE_status <- as.factor(tmp$SuRE_status)
#print(table(tmp$SuRE_status))
#splot2 <- ggplot(tmp, aes(x=hNSC_log2fc, y=delta_hNPC_TSS_Enh_50bp)) +
#  geom_point(aes(color=SuRE_status), alpha=0.5) +
#  scale_color_manual("SuRE_status",
#                     values=c("1" ="#00AFBB","2"= "#E7B800","3"= "#FC4E07"),
#                     labels = c("raQTL", "control SNP", "neither")) +
#  geom_smooth(method = "lm", se=FALSE, color = "black") +
#  stat_cor(label.y = 2,aes(label = ..r.label..)) +
#  labs(y ="PARM prediction TSS Enh", x = "SuRE log2(REF/ALT)", title="spaced 50bp, delta0.1, conc TFBS") + theme_bw()

# 150bp spaced, TSS Enh model
#tmp <- co[co$delta_hNPC_TSS_Enh_150bp > 0.1 | co$delta_hNPC_TSS_Enh_150bp < -0.1, ]
#tmp$SuRE_status <- as.factor(tmp$SuRE_status)
#print(table(tmp$SuRE_status))
#ssplot2 <- ggplot(tmp, aes(x=hNSC_log2fc, y=delta_hNPC_TSS_Enh_150bp)) +
#  geom_point(aes(color=SuRE_status), alpha=0.5) +
#  scale_color_manual("SuRE_status",
#                     values=c("1" ="#00AFBB","2"= "#E7B800","3"= "#FC4E07"),
#                     labels = c("raQTL", "control SNP", "neither")) +
#  geom_smooth(method = "lm", se=FALSE, color = "black") +
#  stat_cor(label.y = 2,aes(label = ..r.label..)) +
#  labs(y ="PARM prediction TSS Enh", x = "SuRE log2(REF/ALT)", title="spaced 150bp, delta0.1, conc TFBS") + theme_bw()


# combined plot
#plot_all <- ggarrange(cplot, ssplot, splot, cplot2, ssplot2, splot2, ncol = 3, nrow =2, common.legend = TRUE, legend="bottom")
#ggsave(paste0(outpath, "hNPC-TSS_vs_hNPC-TSS-Enh_SuRE-CHR22_spacing_14022025_delta01-conctfbs.pdf"),
#       plot_all, unit="mm", width = 300, height = 200)


