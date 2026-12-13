### R Script 
### Variant Calling in a 238-lentil accession
### Author: Thomas Bergmann
### Adapted for lentils: Shameela PM

### Set path
setwd("path/to/VCF/")
#load("lentil_snps_session.RData")

### Load libraries
library(VariantAnnotation)
library(dplyr)
library(ggplot2)
library(cluster)
library(factoextra)
library(tibble)
library(ClusterR)
library(tidyr)
library(ComplexHeatmap)
library(RColorBrewer)
library(purrr)
library(scales)
library(ggrepel)
library(mclust)
library(circlize)
library(paletteer)
library(nnet)
library(ggalluvial)
library(viridisLite)  # load package



#####################################################################
############################ PART 1 #################################
#####################################################################

### Load and prepare data

# Read the two VCF sets
Clustering_Subset <- read.table("./Lentil_238.merged.raw.SNPs.SUBSET.round1.annotations.tsv", header=TRUE, sep="\t")
# lentil: no SNP-array truth set # Truth_Set <- read.table("./TRUTH_SET/Samples_Bna_Minicore_1-135.TRUTH_SET.round1.annotations.tsv", header=TRUE, sep="\t")

### Check distribution of both sets

## Prepare data
Clustering_Subset <- Clustering_Subset %>%
  mutate(log_FS = log(FS + 1), 
         VariantID = paste(CHROM, POS, sep = "_")) %>%
  select(VariantID, CHROM, POS, QD, FS, SOR, MQ, MQRankSum, ReadPosRankSum, log_FS)

# lentil: no SNP-array truth set # Truth_Set <- Truth_Set %>%
# lentil: no SNP-array truth set # 	mutate(log_FS = log(FS + 1),
# lentil: no SNP-array truth set # 		VariantID = paste(CHROM, POS, sep = "_")) %>%
# lentil: no SNP-array truth set # 	select(VariantID, CHROM, POS, QD, FS, SOR, MQ, MQRankSum, ReadPosRankSum, log_FS)


## Create data frame for plotting SNP distribution

# Set different scales for the annotations
QD_breaks <- c(0,10,20,30,40)
QD_limits <- c(0,45)
logFS_breaks <- c(-1,0,2,4)
logFS_limits <- c(-2,6)
MQ_breaks <- c(20,30,40,50,60)
MQ_limits <- c(18,65)
SOR_breaks <- c(0,2,4,6)
SOR_limits <- c(0,8)
MQRS_breaks <- c(-8,-4,0,4,8)
MQRS_limits <- c(-8.2,8.2)
RPRS_breaks <- c(-4,-2,0,2,4)
RPRS_limits <- c(-4.5,4.5)

## Combine data frames for joint plotting
Clustering_Subset$Dataset <- "Clustering Subset"
# lentil: no SNP-array truth set # Truth_Set$Dataset        <- "no Truth Set"

# lentil: no SNP-array truth set # Combined_Annos <- rbind(
# lentil: no SNP-array truth set #   Clustering_Subset,
# lentil: no SNP-array truth set #   Truth_Set
# lentil: no SNP-array truth set # )
# lentil: the B. napus script stacked the clustering subset and the SNP-array truth set here so the density
# plots below show both distributions. Lentil has no SNP array, so only the subset is plotted (one curve per
# annotation). The Dataset column is kept because plot_global_density() colours by it.
Combined_Annos <- Clustering_Subset   # lentil: subset only

# Function to plot global distribution in both sets
plot_global_density <- function(data, var, breaks, limits, label, show_legend = TRUE) {
  ggplot(data, aes(x = !!sym(var), colour = Dataset, fill = Dataset)) +
    geom_density(alpha = 0.6, linewidth = 1) +
    #labs(title = expression("Mini-Core Collection of " * italic("B. napus")), 
    labs(title ="",
         x = paste(label), 
         y = "Density") +
    scale_y_continuous(expand=c(0,0))+
    scale_x_continuous(expand=c(0,0), breaks=breaks, limits=limits)+
    scale_color_manual(
      name = "Dataset",
      values = c("#00BFC4", "#7CAE00"),
      labels = c("5 kb Clustering Subset")   # lentil
    )+
    scale_fill_manual(
      name = "Dataset",
      values = c("#00BFC4", "#7CAE00"),
      labels = c("5 kb Clustering Subset")   # lentil
    )+
    theme(
      plot.title = element_text(colour = "black", size = 16, face = "bold", hjust = 0.5),
      axis.title.x = element_text(colour = "black", size = 14, face = "bold"),
      axis.title.y = element_text(colour = "black", size = 14, face = "bold"),
      axis.text.x = element_text(colour = "black", size = 14, face = "bold"),
      axis.text.y = element_text(colour = "black", size = 14, face = "bold"),
      legend.position = if (show_legend) c(0.75, 0.85) else "none",
      legend.justification = "center",
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.key.width  = unit(1.2, "lines"),
      legend.key.height = unit(1.0, "lines"),
      legend.title = element_blank(),
      legend.text  = element_text(size = 13,face = "bold"),
      plot.title.position = "plot")
}

# Plot QD context annotation for all sets
QD_Plot_Global <- plot_global_density(Combined_Annos, "QD", QD_breaks, QD_limits, "QualByDepth [QD]", show_legend = FALSE)
FS_Plot_Global <- plot_global_density(Combined_Annos, "log_FS", logFS_breaks, logFS_limits, "log(FisherStrand) [FS]", show_legend = TRUE)
SOR_Plot_Global <- plot_global_density(Combined_Annos, "SOR", SOR_breaks, SOR_limits, "StrandOddsRatio [SOR]", show_legend = FALSE)
MQ_Plot_Global <- plot_global_density(Combined_Annos, "MQ", MQ_breaks, MQ_limits, "MappingQuality [MQ]", show_legend = FALSE)
MQRS_Plot_Global <- plot_global_density(Combined_Annos, "MQRankSum", MQRS_breaks, MQRS_limits, "MQRankSum [MQRS]", show_legend = FALSE)
RPRS_Plot_Global <- plot_global_density(Combined_Annos, "ReadPosRankSum", RPRS_breaks, RPRS_limits, "ReadPosRankSum [RPRS]", show_legend = FALSE)

## Combine in one plot
Global_Distribution_Plots <- cowplot::plot_grid(QD_Plot_Global, FS_Plot_Global,
                                                SOR_Plot_Global, MQ_Plot_Global,
                                                MQRS_Plot_Global, RPRS_Plot_Global,
                                                nrow=3, ncol=2, align="hv", scale = 0.9,
                                                labels = c("AUTO"), label_size = 24)
png("./Figures/Global_Distribution_Plots.png", width=4000, height=4500, res=300)
Global_Distribution_Plots
dev.off()

### Variant Context Annotation Clustering

# Label according to hard filtering
Clustering_Subset <- Clustering_Subset %>%
  mutate(PASS = !(
    (QD < 2.0 & !is.na(QD)) | 
      (FS > 60.0 & !is.na(FS)) |
      (SOR > 3.0 & !is.na(SOR)) | 
      (MQ < 40.0 & !is.na(MQ)) |
      (MQRankSum < -12.5 & !is.na(MQRankSum)) |
      (ReadPosRankSum < -8 & !is.na(ReadPosRankSum))
  )
  )

## Mark true sites in the subsets
# Complete Subset
Clustering_Subset <- Clustering_Subset %>%
  mutate(row_id = seq_len(nrow(Clustering_Subset)),
         is_truth = FALSE)   # lentil: no truth set

table(Clustering_Subset$is_truth)
# FALSE   
#683031


table(Clustering_Subset$is_truth, Clustering_Subset$PASS)
#       
#    FALSE   TRUE
#FALSE 300871 382160        

mean(Clustering_Subset$PASS) * 100
#55.95

#55.95% SNPs passed the hard filtering (5kb subset)

## Calculate average annotation metrics

# lentil: no SNP-array truth set # # Summary for the Truth Set
# lentil: no SNP-array truth set # Truth_Summary <- Truth_Set %>%
# lentil: no SNP-array truth set # 	summarise(across(QD:ReadPosRankSum, \(x) median(x, na.rm = TRUE)))
# lentil: no SNP-array truth set # Truth_Summary
# lentil: no SNP-array truth set # #     QD    FS   SOR MQ MQRankSum ReadPosRankSum
# lentil: no SNP-array truth set # #1 23.39 0.619 0.672 60         0            0.1

# lentil: no SNP-array truth set # # Check the total number of true variants that passed hard filtering
# lentil: no SNP-array truth set # Truth_Set_Filtered <- Truth_Set %>%
# lentil: no SNP-array truth set # 						mutate(PASS = !(
# lentil: no SNP-array truth set # 							(QD < 2.0 & !is.na(QD)) | 
# lentil: no SNP-array truth set # 							(FS > 60.0 & !is.na(FS)) |
# lentil: no SNP-array truth set # 							(SOR > 3.0 & !is.na(SOR)) | 
# lentil: no SNP-array truth set # 							(MQ < 40.0 & !is.na(MQ)) |
# lentil: no SNP-array truth set # 							(MQRankSum < -12.5 & !is.na(MQRankSum)) |
# lentil: no SNP-array truth set # 							(ReadPosRankSum < -8 & !is.na(ReadPosRankSum))
# lentil: no SNP-array truth set # 							)
# lentil: no SNP-array truth set # 						)

# lentil: no SNP-array truth set # table(Truth_Set_Filtered$PASS)
# lentil: no SNP-array truth set # #FALSE  TRUE 
# lentil: no SNP-array truth set # #  343 34441 

# lentil: no SNP-array truth set # Truth_Summary_PASS <- Truth_Set_Filtered %>%
# lentil: no SNP-array truth set # 	filter(PASS == TRUE) %>%
# lentil: no SNP-array truth set # 	summarise(across(QD:ReadPosRankSum, \(x) median(x, na.rm = TRUE)))
# lentil: no SNP-array truth set # Truth_Summary_PASS
# lentil: no SNP-array truth set # #     QD    FS   SOR MQ MQRankSum ReadPosRankSum
# lentil: no SNP-array truth set # #1 23.41 0.589 0.67 60         0            0.1

# lentil: no SNP-array truth set # Truth_Summary_FAIL <- Truth_Set_Filtered %>%
# lentil: no SNP-array truth set # 	filter(PASS == FALSE) %>%
# lentil: no SNP-array truth set # 	summarise(across(QD:ReadPosRankSum, \(x) median(x, na.rm = TRUE)))
# lentil: no SNP-array truth set # Truth_Summary_FAIL


# Summary for Subset
Subset_Summary <- Clustering_Subset %>%
  summarise(across(QD:ReadPosRankSum, \(x) median(x, na.rm = TRUE)))
Subset_Summary

#QD    FS  SOR    MQ MQRankSum ReadPosRankSum
#1 17.06 0.624 0.99 44.19    -0.328          0.139

# Summary for Subset PASS
Subset_Pass_Summary <- Clustering_Subset %>%
  filter(PASS == TRUE) %>%
  summarise(across(QD:ReadPosRankSum, \(x) median(x, na.rm = TRUE)))
Subset_Pass_Summary
#QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#1 22.64 0.648 0.875 52.09    -0.458          0.141

# Summary for Subset FAIL
Subset_Fail_Summary <- Clustering_Subset %>%
  filter(PASS == FALSE) %>%
  summarise(across(QD:ReadPosRankSum, \(x) median(x, na.rm = TRUE)))
Subset_Fail_Summary
#QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#1 12.75 0.522 1.288 35.67    -0.253          0.126

## Calculate relationships among context annotations

# Pearson's Correlations
cor_matrix_subset <- Clustering_Subset %>%
  select(QD, FS, SOR, MQ, MQRankSum, ReadPosRankSum) %>%
  cor(use="pairwise.complete.obs")

#####################################################################
############################ PART 2 #################################
#####################################################################

## Principal Component Analysis (PCA)
set.seed(123)

# Scale the features (Z-score normalization)
scaled_Subset <- scale(Clustering_Subset[, c("QD", "FS", "SOR", "MQ", "MQRankSum", "ReadPosRankSum")])
# Convert to df
scaled_Subset <- as.data.frame(scaled_Subset)
# Add row ids
scaled_Subset$row_id <- Clustering_Subset$row_id
# Add VariantIDs
scaled_Subset$VariantID <- Clustering_Subset$VariantID

# Label hard filtered variants in the subsets
Clustering_Subset <- Clustering_Subset %>%
  mutate(hardfiltered = case_when(
    PASS == TRUE ~ "Good",
    PASS == FALSE ~ "Bad",
    TRUE ~ "NA"
  ))

# Merge scaled data to original subsets
Clustering_Subset <- Clustering_Subset %>%
  left_join(scaled_Subset, by="row_id") %>%
  rename(VariantID = VariantID.x,
         QD_scaled = QD.y,
         FS_scaled = FS.y,
         MQ_scaled = MQ.y,
         SOR_scaled = SOR.y,
         MQRankSum_scaled = MQRankSum.y,
         ReadPosRankSum_scaled = ReadPosRankSum.y,
         QD = QD.x,
         FS = FS.x,
         MQ = MQ.x,
         SOR = SOR.x,
         MQRankSum = MQRankSum.x,
         ReadPosRankSum = ReadPosRankSum.x) %>%
  select(row_id, VariantID, is_truth, hardfiltered,
         QD, FS, SOR, MQ, MQRankSum, ReadPosRankSum, QD_scaled, FS_scaled, SOR_scaled, MQ_scaled,
         MQRankSum_scaled, ReadPosRankSum_scaled)

# Create a subset of subsets for PCA - aim at ~100k variants with complete annotation profiles
Subset_idx <- sample(1:nrow(Clustering_Subset), 115000)

PCA_Subset <- na.omit(Clustering_Subset[Subset_idx, ])

# Select scaled annotation columns for PCA
Annotations <- c("QD_scaled", "FS_scaled", "SOR_scaled", 
                 "MQ_scaled", "MQRankSum_scaled", "ReadPosRankSum_scaled")

# Check NAs
colSums(is.na(PCA_Subset[, Annotations]))	 

# Run PCA on normalized data (six annotations)
PCA_res6_Subset <- prcomp(PCA_Subset[, Annotations], 
                          center = FALSE, scale. = FALSE)

# Scree Plots
Scree_Plot_Subset <- fviz_eig(PCA_res6_Subset,
                              addlabels=TRUE, hjust = 0.5, ylim = c(0,40),
                              main = paste0("Clustering Subset (Sampled: n = ", format(nrow(PCA_Subset), big.mark = ","), ")"),
                              ggtheme = theme(
                                plot.title = element_text(colour = "black", size = 12, face = "bold", hjust = 0.5),
                                axis.title.x = element_text(colour = "black", size = 12, face = "bold"),
                                axis.title.y = element_text(colour = "black", size = 12, face = "bold"),
                                axis.text.x = element_text(colour = "black", size = 12, face = "bold"),
                                axis.text.y = element_text(colour = "black", size = 12, face = "bold"),
                                legend.position = "right",
                                legend.title = element_text(face = "bold", size = 12),
                                legend.text = element_text(size = 12)
                              )) +
  scale_y_continuous(expand=c(0,0))

png("./Figures/Scree_Plot_6Annotations_Darmor.png", width=2500, height=2000, res=300)
Scree_Plot_Subset
dev.off()

# Create loading plots
Biplot_6Annos_Subset_PC1_PC2 <- fviz_pca_var(PCA_res6_Subset, axes = c(1,2),
                                             col.var = "contrib", # Color by contributions to the PC
                                             gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
                                             repel = TRUE,     # Avoid text overlapping
                                             title = " ",
                                             ggtheme = theme(
                                               plot.title = element_text(colour = "black", size = 16, face = "bold", hjust = 0.5),
                                               axis.title.x = element_text(colour = "black", size = 14, face = "bold"),
                                               axis.title.y = element_text(colour = "black", size = 14, face = "bold"),
                                               axis.text.x = element_text(colour = "black", size = 14, face = "bold"),
                                               axis.text.y = element_text(colour = "black", size = 14, face = "bold"),
                                               legend.position = "right",
                                               legend.title = element_text(face = "bold", size = 12),
                                               legend.text = element_text(size = 12)
                                             ))

Biplot_6Annos_Subset_PC1_PC3 <- fviz_pca_var(PCA_res6_Subset, axes = c(1,3),
                                             col.var = "contrib", # Color by contributions to the PC
                                             gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
                                             repel = TRUE,     # Avoid text overlapping
                                             title = " ",
                                             ggtheme = theme(
                                               plot.title = element_text(colour = "black", size = 16, face = "bold", hjust = 0.5),
                                               axis.title.x = element_text(colour = "black", size = 14, face = "bold"),
                                               axis.title.y = element_text(colour = "black", size = 14, face = "bold"),
                                               axis.text.x = element_text(colour = "black", size = 14, face = "bold"),
                                               axis.text.y = element_text(colour = "black", size = 14, face = "bold"),
                                               legend.position = "right",
                                               legend.title = element_text(face = "bold", size = 12),
                                               legend.text = element_text(size = 12)
                                             ))

Biplot_6Annos_Subset_PC2_PC3 <- fviz_pca_var(PCA_res6_Subset, axes = c(2,3),
                                             col.var = "contrib", # Color by contributions to the PC
                                             gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
                                             repel = TRUE,     # Avoid text overlapping
                                             title = " ",
                                             ggtheme = theme(
                                               plot.title = element_text(colour = "black", size = 16, face = "bold", hjust = 0.5),
                                               axis.title.x = element_text(colour = "black", size = 14, face = "bold"),
                                               axis.title.y = element_text(colour = "black", size = 14, face = "bold"),
                                               axis.text.x = element_text(colour = "black", size = 14, face = "bold"),
                                               axis.text.y = element_text(colour = "black", size = 14, face = "bold"),
                                               legend.position = "right",
                                               legend.title = element_text(face = "bold", size = 12),
                                               legend.text = element_text(size = 12)
                                             ))


Biplots_6Annotations_Subset <- cowplot::plot_grid(Biplot_6Annos_Subset_PC1_PC2, Biplot_6Annos_Subset_PC2_PC3,
                                                  Biplot_6Annos_Subset_PC1_PC3,
                                                  nrow=3, ncol=1, align="hv", labels = c("A","B","C"),
                                                  label_size = 18, scale = 1)
png("./Figures/Biplots_6Annotations_Subset.png", width=2000, height=3500, res=300)
Biplots_6Annotations_Subset
dev.off()


# Check significance for FS and SOR
cor.test(Clustering_Subset$FS, Clustering_Subset$SOR, alternative="greater", method="pearson", conf.level = 0.95)
#        Pearson's product-moment correlation

#Pearson's product-moment correlation

#data:  Clustering_Subset$FS and Clustering_Subset$SOR
#t = 551.82, df = 683029, p-value < 2.2e-16
#alternative hypothesis: true correlation is greater than 0
#95 percent confidence interval:
 #0.5539158 1.0000000
#sample estimates:
  #    cor 
#0.5552939 

# Create color palette and heatmap for clustering subset
coul <- circlize::colorRamp2(c(1,0.5,0,-0.5,-1),c("#172869FF","#088BBEFF","#F1F4EEFF","#E9A17CFF","#803233FF"))
cor_matrix_heatmap_subset <- Heatmap(cor_matrix_subset, col=coul,
                                     show_row_names=TRUE,
                                     row_dend_width=unit(1,"cm"),
                                     column_dend_height=unit(.5,"cm"),
                                     heatmap_legend_param=list(
                                       title=expression(bold("r")),
                                       title_position="leftcenter-rot",
                                       legend_height=unit(6,"cm"),
                                       labels_gp=gpar(fontsize=10,fontface="bold"),
                                       labels=c("-1","-0.5","0","0.5","1"),
                                       border="black"),
                                     border=TRUE,
                                     column_title="",
                                     row_title=NULL,
                                     use_raster=TRUE,
                                     raster_quality=10,						  
                                     cell_fun = function(j, i, x, y, width, height, fill) {
                                       grid.text(
                                         sprintf("%.2f", cor_matrix_subset[i, j]),  # format numbers (2 decimals)
                                         x, y,
                                         gp = gpar(fontsize = 8, fontface = "bold", col = "black")
                                       )
                                     }
)
cor_matrix_heatmap_subset

png("./Figures/Heatmap_Correlation_Annotations_Lentil_SNPs.png", width = 3000, height = 2500, res = 350)
draw(cor_matrix_heatmap_subset)
dev.off()

#####################################################################
############################ PART 3 #################################
#####################################################################

### Gaussian-Mixture Model-based Clustering
## GATK hard filter thresholds
GATK_Thresholds_List <- list(
  QD  = 2,
  FS  = 60,
  MQ  = 40,
  SOR = 3,
  MQRankSum = -12.5,
  ReadPosRankSum = -8
)

# Function to calculate HF violations
count_hf_violations <- function(df, thresholds) {
  df %>%
    rowwise() %>%
    mutate(
      HF_Violations = sum(
        QD < thresholds$QD,
        FS > thresholds$FS,
        MQ < thresholds$MQ,
        SOR > thresholds$SOR,
        MQRankSum < thresholds$MQRankSum,
        ReadPosRankSum < thresholds$ReadPosRankSum,
        na.rm = TRUE
      )
    ) %>%
    ungroup()
}

# Summarise HF violations row-wise and add to dataframe
Clustering_Subset <- count_hf_violations(Clustering_Subset, GATK_Thresholds_List)

### Clustering analysis

# Prepare the raw set
Clustering_Subset_Complete <- na.omit(Clustering_Subset)


## GMM-based Clustering

# Prepare the data 
Opt_Cluster_Subset <- Clustering_Subset_Complete %>%
  select(QD_scaled, FS_scaled, SOR_scaled, MQ_scaled, MQRankSum_scaled, ReadPosRankSum_scaled)

# Identify opimal cluster number
Opt_Clustering_Subset_Complete = Optimal_Clusters_GMM(Opt_Cluster_Subset, max_clusters = 10, criterion = "BIC", 
                                                      dist_mode = "maha_dist", seed_mode = "random_subset",
                                                      km_iter = 10, em_iter = 100, var_floor = 1e-10, 
                                                      plot_data = T)

# Create data frames for plotting
GMM_DF_Subset <- data.frame(
  clusters = 1:length(Opt_Clustering_Subset_Complete),
  BIC = Opt_Clustering_Subset_Complete
)

GMM_deltaBIC_Subset <- bind_rows(
  data.frame(Clusters = 1:length(Opt_Clustering_Subset_Complete), 
             BIC = Opt_Clustering_Subset_Complete) %>%
    mutate(Delta_BIC = BIC - min(BIC)))

# Create the delta BIC plot
DeltaBIC_SubsetPlot <- ggplot(GMM_deltaBIC_Subset, aes(x = Clusters, y = Delta_BIC)) +
  geom_line(linewidth = 1.1, color="#1F77B4") +
  geom_point(size = 2, color="#1F77B4") +
  geom_vline(xintercept = 5, linetype = "dotted", size = 1) +
  geom_text_repel(aes(label = scales::comma(Delta_BIC)),
                  size = 4,
                  nudge_x = 0.75,
                  #nudge_y = -2,
                  show.legend = FALSE,
                  max.overlaps = Inf,   # allow many labels
                  box.padding = 0.5,
                  point.padding = 0.2,
                  segment.color = "black") +											 
  scale_x_continuous(breaks = 1:10, limits = c(1, 11)) +
  scale_y_continuous(labels = scales::label_number(big.mark=","), breaks = seq(0, 6000000, 1000000), limits=c(0,6500000)) +
  labs(#title = "GMM Model Selection via ΔBIC",
    title = "",
    x = "Number of Components (Gaussians)",
    y = expression(Delta*"BIC (rel. to last component)")) +
  theme_gray(base_size = 14) +
  theme(
    plot.title = element_text(colour = "black", size = 16, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 13, hjust = 0.5),
    axis.title.x = element_text(colour = "black", size = 14, face = "bold"),
    axis.title.y = element_text(colour = "black", size = 14, face = "bold"),
    axis.text.x = element_text(colour = "black", size = 13, face = "bold"),
    axis.text.y = element_text(colour = "black", size = 13, face = "bold"),
    legend.position = "none",
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 12),
    plot.margin = margin(t = 5, r = 5, b = 5, l = 5)
  )
DeltaBIC_SubsetPlot

png("./Figures/DeltaBIC_Lentil_SNPs.png", width = 3000, height = 2000, res = 300)
DeltaBIC_SubsetPlot
dev.off()

## Set up the models and run them across the subsets

# five cluster   # lentil: k = 5 from the dBIC elbow (B. napus: k = 3)
GMM_K5_Subset <- GMM(
  data = Opt_Cluster_Subset,
  gaussian_comps = 5,
  dist_mode = "maha_dist",
  seed_mode = "random_subset",
  km_iter = 10,
  em_iter = 100,
  var_floor = 1e-10
)

# --- Predict cluster memberships ---

# for five cluster
pred_GMM_K5_Subset <- predict_GMM(Opt_Cluster_Subset, 
                                  GMM_K5_Subset$centroids, 
                                  GMM_K5_Subset$covariance_matrices,
                                  GMM_K5_Subset$weights)

# --- Add predictions to the main dataset ---
Clustering_Subset_Complete <- Clustering_Subset_Complete %>%
  mutate(
    GMM_K5 = as.factor(pred_GMM_K5_Subset$cluster_labels)
  )

# take the same random subset that was used for PCA
PCA_GMM_Labelled_Subset <- PCA_Subset %>%
  left_join(Clustering_Subset_Complete %>% select(VariantID, starts_with("GMM")),
            by = "VariantID")

table(Clustering_Subset_Complete$GMM_K5)
#1      2      3      4      5 
#157738  82665  58299  52315 167253 

table(Clustering_Subset_Complete$GMM_K5, Clustering_Subset_Complete$is_truth) #lentil no truth set
#FALSE
#1 157738
#2  82665
#3  58299
#4  52315
#5 167253

# Summarize metrics for K5
K5_Clustering_Subset_Complete_Summary <- Clustering_Subset_Complete %>%
  group_by(GMM_K5) %>%
  summarise(across(QD:ReadPosRankSum, \(x) median(x, na.rm = TRUE)))  
print(K5_Clustering_Subset_Complete_Summary)

# A tibble: 5 × 7
#GMM_K5    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<fct>  <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
# 1 1      11.7   0    0.693  40.2    -0.252          0.145
#2 2       5.29 10.3  2.22   44.2    -1.15           0.126
#3 3      15.6  28.8  3.26   42.9    -0.842          0.085
#4 4      28.9   1.34 0.637  60       0              0.116
#5 5      11.5   3.09 0.843  44.2    -0.431          0.157

table(Clustering_Subset_Complete$hardfiltered)
#Bad   Good 
#229477 288793

table(Clustering_Subset_Complete$hardfiltered, Clustering_Subset_Complete$is_truth)
#FALSE
#Bad  229477
#Good 288793

# Summarize metrics for hard filtered
HF_Subset_Summary <- Clustering_Subset_Complete %>%
  group_by(hardfiltered) %>%
  summarise(across(QD:ReadPosRankSum, \(x) median(x, na.rm = TRUE)))  
print(HF_Subset_Summary)
#A tibble: 2 × 7
#hardfiltered    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<chr>        <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1 Bad           8.61  3.24 1.18   36.2    -0.253          0.126
#2 Good         13.9   2.17 0.804  51.2    -0.463          0.141


# Label clusters
# lentil: names set from the K5 medians above (cluster numbers can change between runs - check the medians):
#   Good           = QD ~29, MQ 60, low FS/SOR (HF pass ~99%)
#   Medium         = QD ~11.5, FS ~3, MQ ~44
#   Low_MQ         = QD ~11.7, FS 0, SOR 0.693, MQ ~40 (not used for training)
#   Bad_LowQD      = QD ~5, FS ~10
#   Bad_StrandBias = FS ~29, SOR ~3.3
Clustering_Subset_Complete$GMM_K5 <- factor(
  Clustering_Subset_Complete$GMM_K5,
  levels = c(1, 2, 3, 4, 5),
  labels = c("Low_MQ", "Bad_LowQD", "Bad_StrandBias", "Good", "Medium")
)


## Add probabilities of GMM K5 to dataframe
# lentil: column number = cluster number from the labels above
Clustering_Subset_Complete$GMM_K5_Good <- pred_GMM_K5_Subset$cluster_proba[, 4]
Clustering_Subset_Complete$GMM_K5_Med <- pred_GMM_K5_Subset$cluster_proba[, 5]
Clustering_Subset_Complete$GMM_K5_Low_MQ <- pred_GMM_K5_Subset$cluster_proba[, 1]
Clustering_Subset_Complete$GMM_K5_Bad_LowQD <- pred_GMM_K5_Subset$cluster_proba[, 2]
Clustering_Subset_Complete$GMM_K5_Bad_StrandBias <- pred_GMM_K5_Subset$cluster_proba[, 3]

## Illustrate variant flow with alluvial Plots

# Prepare dataframes
Subset_Alluvial_GMM <- Clustering_Subset_Complete %>%
  select(VariantID, hardfiltered, GMM_K5) %>%
  mutate(
    hardfiltered = factor(hardfiltered, levels = c("Good", "Bad")),
    GMM_K5 = factor(GMM_K5, levels = c("Good", "Medium", "Low_MQ", "Bad_LowQD", "Bad_StrandBias"))
  ) %>%
  dplyr::count(hardfiltered, GMM_K5, name = "freq")

Subset_Alluvial_GMM <- Subset_Alluvial_GMM %>%
  mutate(across(
    c(hardfiltered, GMM_K5),
    ~ factor(recode(.,
                    "Good" = "High",
                    "Medium" = "Intermediate",
                    "Low_MQ" = "Low (MQ)",
                    "Bad_LowQD" = "Low (QD)",
                    "Bad_StrandBias" = "Low (strand bias)",
                    "Bad" = "Low"
    ),
    levels = c("High", "Intermediate", "Low (MQ)", "Low (QD)", "Low (strand bias)", "Low"))
  ))


# Color palette
my_colors <- c(
  "High"   = "#0E7175",
  "Intermediate" = "#808BC5",
  "Low (MQ)" = "#E7B800",
  "Low (QD)" = "#8C6D31",
  "Low (strand bias)" = "#E67AB5",
  "Low"    = "#ED773C"
)	

# Alluvial plot
Alluvial_Plot_Subset_Two_Comparison <- ggplot(
  Subset_Alluvial_GMM,
  aes(
    axis1 = hardfiltered,
    axis2 = GMM_K5,
    y     = freq
  )
) +
  geom_alluvium(aes(fill = GMM_K5), width = 1/12) +
  geom_stratum(aes(fill = after_stat(stratum)), color = "black") +
  #geom_text(
  #  stat = "stratum",
  #  aes(label = after_stat(stratum)),
  #  size = 4
  #) +
  scale_fill_manual(values = my_colors, name = "Variant Quality Class") +
  scale_x_discrete(
    limits = c("hardfiltered", "GMM_K5"),
    labels = c("Hard Filters", "GMM (k = 5)")
  ) +
  scale_y_continuous(
    labels = scales::label_number(big.mark=","),
    #breaks = c(500000, 1000000, 1500000),
    limits = c(0, 550000)   # lentil: ~518k complete SNPs
  ) +
  labs(
    x = "",
    y = "Number of variants"
  ) +
  theme_gray(base_size = 14) +
  theme(
    axis.title.x  = element_text(face = "bold", color="black"),
    axis.title.y  = element_text(face = "bold", color="black"),
    axis.text.x   = element_text(face = "bold", color="black"),
    axis.text.y   = element_text(face = "bold", color="black"),
    legend.position = c(0.5, 1),
    legend.direction = "horizontal",
    legend.justification = c(0.5, 1),
    legend.title = element_text(face = "bold", color="black", size = 11),
    legend.text  = element_text(size = 10, color="black"),
    legend.background = element_blank(),
    legend.box.background = element_blank(),
    plot.margin = margin(t = 5, r = 5, b = 5, l = 5)
  )

### plot best model fit and alluvial plots together
Model_Output <- cowplot::plot_grid(DeltaBIC_SubsetPlot,
                                   Alluvial_Plot_Subset_Two_Comparison,
                                   nrow=1, ncol=2, align = "hv",
                                   scale = 0.99, labels="AUTO", label_size=24)
png("./Figures/Model_Output.png", width=4500, height=2000, res=300)
Model_Output
dev.off()


#take the same random subset that was used for PCA
Clustering_Subset_PCA <- PCA_Subset %>%
  left_join(Clustering_Subset_Complete %>% select(VariantID, GMM_K5),
            by = "VariantID") %>%
  mutate(hardfiltered = factor(
    recode(hardfiltered,
           "Good" = "PASS",
           "Bad" = "FAIL"
    ),
    levels = c("PASS", "FAIL"))
  ) %>%
  mutate(GMM_K5 = factor(
    recode(GMM_K5,
           "Good" = "High",
           "Medium" = "Intermediate",
           "Low_MQ" = "Low (MQ)",
           "Bad_LowQD" = "Low (QD)",
           "Bad_StrandBias" = "Low (strand bias)"
    ),
    levels = c("High", "Intermediate", "Low (MQ)", "Low (QD)", "Low (strand bias)"))
  )


# Biplots for k = 5 clustering

my_colors <- c(
  "High"   = "#0E7175",
  "Intermediate" = "#808BC5",
  "Low (MQ)" = "#E7B800",
  "Low (QD)" = "#8C6D31",
  "Low (strand bias)" = "#E67AB5",
  "Low"    = "#ED773C"
)	

### ### GMM Clustering
Biplot_Ind_Var_K5_GMM_PC1_PC2 <- fviz_pca_biplot(PCA_res6_Subset, axes = c(1,2),
                                                 geom.ind = "point",
                                                 habillage = Clustering_Subset_PCA$GMM_K5,
                                                 addEllipses = TRUE,
                                                 ellipse.level = 0.95,
                                                 title = paste0("GMM [k = 5; n = ", format(nrow(Clustering_Subset_PCA), big.mark = ","), "]"),   # lentil
                                                 col.var="black",
                                                 palette = my_colors,
                                                 repel = TRUE,        # <-- Important!
                                                 labelsize = 3,       # reduce label size
                                                 pointsize = 1.5) +
  labs(color = "Variant Quality Class",
       shape = "Variant Quality Class",
       fill = "Variant Quality Class") +
  theme_gray(base_size = 14) +
  theme(
    plot.title = element_text(colour = "black", size = 16, face = "bold", hjust = 0.5),
    axis.title.x = element_text(colour = "black", size = 14, face = "bold"),
    axis.title.y = element_text(colour = "black", size = 14, face = "bold"),
    axis.text.x = element_text(colour = "black", size = 14, face = "bold"),
    axis.text.y = element_text(colour = "black", size = 14, face = "bold"),
    legend.position = "inside",
    legend.position.inside = c(0.2, 0.8),
    legend.background = element_blank(),
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 10))

Biplot_Ind_Var_K5_GMM_PC1_PC3 <- fviz_pca_biplot(PCA_res6_Subset, axes = c(1,3),
                                                 geom.ind = "point",
                                                 habillage = Clustering_Subset_PCA$GMM_K5,
                                                 addEllipses = TRUE,
                                                 ellipse.level = 0.95,
                                                 title = " ",
                                                 col.var="black",
                                                 palette = my_colors,
                                                 repel = TRUE,        # <-- Important!
                                                 labelsize = 3,       # reduce label size
                                                 pointsize = 1.5) +
  theme_gray(base_size = 14) +
  theme(
    plot.title = element_text(colour = "black", size = 16, face = "bold", hjust = 0.5),
    axis.title.x = element_text(colour = "black", size = 14, face = "bold"),
    axis.title.y = element_text(colour = "black", size = 14, face = "bold"),
    axis.text.x = element_text(colour = "black", size = 14, face = "bold"),
    axis.text.y = element_text(colour = "black", size = 14, face = "bold"),
    legend.position = "none",
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(size = 14))

Biplot_Ind_Var_K5_GMM_PC2_PC3 <- fviz_pca_biplot(PCA_res6_Subset, axes = c(2,3),
                                                 geom.ind = "point",
                                                 habillage = Clustering_Subset_PCA$GMM_K5,
                                                 addEllipses = TRUE,
                                                 ellipse.level = 0.95,
                                                 title = " ",
                                                 col.var="black",
                                                 palette = my_colors,
                                                 repel = TRUE,        # <-- Important!
                                                 labelsize = 3,       # reduce label size
                                                 pointsize = 1.5) +
  theme_gray(base_size = 14) +
  theme(
    plot.title = element_text(colour = "black", size = 16, face = "bold", hjust = 0.5),
    axis.title.x = element_text(colour = "black", size = 14, face = "bold"),
    axis.title.y = element_text(colour = "black", size = 14, face = "bold"),
    axis.text.x = element_text(colour = "black", size = 14, face = "bold"),
    axis.text.y = element_text(colour = "black", size = 14, face = "bold"),
    legend.position = "none",
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(size = 14))	

## Plot all together in one common plot (horizontally):
Biplots_Var_Ind_HF_vs_GMM_Horizontal <- cowplot::plot_grid(
  Biplot_Ind_Var_K5_GMM_PC1_PC2,
  Biplot_Ind_Var_K5_GMM_PC2_PC3, 
  Biplot_Ind_Var_K5_GMM_PC1_PC3,
  nrow=3, ncol=1, align="hv", labels = c("A","B","C"),
  label_size = 20)
png("./Figures/Biplots_Var_Ind_GMM.png",  width=2500, height=4500, res=350)
Biplots_Var_Ind_HF_vs_GMM_Horizontal
dev.off()


# check the correlation among the annotations and the probs
cor_vars <- Clustering_Subset_Complete  %>%
  select(QD, FS, MQ, SOR, MQRankSum, ReadPosRankSum, GMM_K5_Good, GMM_K5_Med, GMM_K5_Low_MQ, GMM_K5_Bad_LowQD, GMM_K5_Bad_StrandBias) %>%
  cor(use="pairwise.complete.obs")

cor.test(Clustering_Subset_Complete$FS, Clustering_Subset_Complete$GMM_K5_Bad_StrandBias, alternative="greater", method="pearson", conf.level = 0.95)
#Pearson's product-moment correlation

#data:  Clustering_Subset_Complete$FS and Clustering_Subset_Complete$GMM_K5_Bad_StrandBias
#t = 589.67, df = 518268, p-value < 2.2e-16
#alternative hypothesis: true correlation is greater than 0
#95 percent confidence interval:
#0.6322907 1.0000000
#sample estimates:
#      cor 
#0.6336601 

cor.test(Clustering_Subset_Complete$SOR, Clustering_Subset_Complete$GMM_K5_Bad_StrandBias, alternative="greater", method="pearson", conf.level = 0.95)
#        Pearson's product-moment correlation
#data:  Clustering_Subset_Complete$SOR and Clustering_Subset_Complete$GMM_K5_Bad_StrandBias
#t = 556.84, df = 518268, p-value < 2.2e-16
#alternative hypothesis: true correlation is greater than 0
#95 percent confidence interval:
#  0.610394 1.000000
#sample estimates:
 # cor 
#0.6118256 

coul <- circlize::colorRamp2(c(1,0.5,0,-0.5,-1),c("#172869FF","#088BBEFF","#F1F4EEFF","#E9A17CFF","#803233FF"))

cor_vars_heatmap <- Heatmap(cor_vars, col=coul,
                            show_row_names=TRUE,
                            row_dend_width=unit(4,"cm"),
                            column_dend_height=unit(1,"cm"),
                            heatmap_legend_param=list(
                              title=expression(bold("R2")),
                              title_position="leftcenter-rot",
                              legend_height=unit(6,"cm"),
                              labels_gp=gpar(fontsize=10,fontface="bold"),
                              labels=c("-1","-0.5","0","0.5","1"),
                              border="black"),
                            border=TRUE,
                            column_title="",
                            row_title=NULL,
                            use_raster=TRUE,
                            raster_quality=10,						  
                            cell_fun = function(j, i, x, y, width, height, fill) {
                              grid.text(
                                sprintf("%.2f", cor_vars[i, j]),  # format numbers (2 decimals)
                                x, y,
                                gp = gpar(fontsize = 8, fontface = "bold", col = "black")
                              )
                            }
)
cor_vars_heatmap
png("./Figures/Heatmap_Correlation_Annotations_Probs_K5_Lentil_SNPs.png", width = 3000, height = 2500, res = 350)
draw(cor_vars_heatmap)
dev.off()


Clustering_Subset_Complete$GMM_K5 <- factor(
  Clustering_Subset_Complete$GMM_K5,
  levels = c("Good", "Medium", "Low_MQ", "Bad_LowQD", "Bad_StrandBias")
)

## Run a multinomial/ordinal logistic regression to identify the features 
model <- multinom(GMM_K5 ~ QD + FS + MQ + SOR + MQRankSum + ReadPosRankSum, data = Clustering_Subset_Complete, Hess=TRUE)
# weights:  40 (28 variable)
#initial  value 834123.386881 
#iter  10 value 627676.641013
#iter  20 value 560441.690005
#iter  30 value 386431.706273
#iter  40 value 152915.613122
#iter  50 value 146586.692963
#iter  60 value 141362.185239
#iter  70 value 141324.452420
#iter  70 value 141324.452420
#final  value 141324.422275 
#converged

summary(model)
#Call:
  #multinom(formula = GMM_K5 ~ QD + FS + MQ + SOR + MQRankSum + 
#             ReadPosRankSum, data = Clustering_Subset_Complete, Hess = TRUE)

#Coefficients:
 # (Intercept)          QD         FS        MQ        SOR  MQRankSum ReadPosRankSum
#Medium            74.12671 -0.04299487  0.1572718 -1.270295 -0.8110124 -0.2436063     0.03597298
#Low_MQ            79.19253 -0.04049524 -2.8549631 -1.328403 -0.8804056 -0.2199770     0.09130317
#Bad_LowQD         66.89269 -0.38182608  0.9946761 -1.294209  2.5525133 -0.7389756    -0.06421234
#Bad_StrandBias    50.02675  0.17857512  1.3543531 -1.273321  3.8383260 -0.1345656    -0.08315946

#Std. Errors:
  #(Intercept)          QD          FS           MQ        SOR   MQRankSum ReadPosRankSum
#Medium          0.04537743 0.001051108 0.003877468 0.0009406374 0.02353260 0.009137057     0.01248354
#Low_MQ          0.05510845 0.001079990 0.012332035 0.0010634836 0.02677488 0.009879957     0.01298396
#Bad_LowQD       0.04947105 0.002379668 0.005848854 0.0013457471 0.02812198 0.012660320     0.01627182
#Bad_StrandBias  0.09691413 0.002795033 0.006555443 0.0017015639 0.03068577 0.015111122     0.02104567

#Residual Deviance: 282648.8 
#AIC: 282704.8 



exp(coef(model))
#(Intercept)        QD         FS        MQ        SOR MQRankSum ReadPosRankSum
#Medium         1.558903e+32 0.9579163 1.17031363 0.2807489  0.4444079 0.7837962      1.0366278
#Low_MQ         2.471045e+34 0.9603137 0.05755794 0.2648998  0.4146147 0.8025373      1.0956011
#Bad_LowQD      1.124929e+29 0.6826138 2.70384841 0.2741147 12.8393324 0.4776029      0.9378058
#Bad_StrandBias 5.325260e+21 1.1955127 3.87425379 0.2799005 46.4476562 0.8740955      0.9202044



#####################################################################
############################ PART 4 #################################
#####################################################################

### Constructing a training set

## Stratify good variants
good_strat1_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Good" &
           GMM_K5_Good >= 0.0 & GMM_K5_Good <= 0.25)
good_strat2_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Good" &
           GMM_K5_Good >= 0.25 & GMM_K5_Good <= 0.5)
good_strat3_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Good" &
           GMM_K5_Good >= 0.5 & GMM_K5_Good <= 0.6)
good_strat4_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Good" &
           GMM_K5_Good >= 0.6 & GMM_K5_Good <= 0.7)
good_strat5_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Good" &
           GMM_K5_Good >= 0.7 & GMM_K5_Good <= 0.8)
good_strat6_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Good" &
           GMM_K5_Good >= 0.8 & GMM_K5_Good <= 0.9)
good_strat7_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Good" &
           GMM_K5_Good >= 0.9)

## Check metrics
good_strat1_summary	<- good_strat1_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(good_strat1_summary)
#A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1     0    NA    NA    NA    NA        NA             NA
sum(good_strat1_prob$HF_Violations)
#[1] 0

good_strat2_summary	<- good_strat2_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(good_strat2_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1    20  15.3  8.45  2.10  55.7         0          0.199
sum(good_strat2_prob$HF_Violations)
#[1] 4

good_strat3_summary	<- good_strat3_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(good_strat3_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1   175  18.9     0 0.892  56.3         0          0.241

sum(good_strat3_prob$HF_Violations)
#[1] 10

good_strat4_summary	<- good_strat4_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(good_strat4_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1   214  18.2     0 0.718  56.6         0         0.0215

sum(good_strat4_prob$HF_Violations)
#[1] 16

good_strat5_summary	<- good_strat5_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(good_strat5_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1   367  10.7     0 0.896  57.8         0              0

sum(good_strat5_prob$HF_Violations)
#[1] 27

good_strat6_summary	<- good_strat6_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(good_strat6_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1  1932  3.75     0 0.685    60         0          0.120

sum(good_strat6_prob$HF_Violations)
#[1] 185

good_strat7_summary	<- good_strat7_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(good_strat7_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
  #1 49607  29.2  1.45 0.634    60         0          0.116

sum(good_strat7_prob$HF_Violations)
#[1] 383

# Prepare GATK thresholds
GATK_Thresholds <- data.frame(
  Metric = c("QD", "FS", "SOR", "MQ", "MQRankSum", "ReadPosRankSum"),
  Threshold = c(2.0, 60.0, 3.0, 40.0, -12.5, -8.0)
)

GATK_Thresholds$Metric <- factor(GATK_Thresholds$Metric, levels = c("QD", "FS", "SOR", "MQ", "MQRankSum", "ReadPosRankSum"))

## Analyse variant context annotations across the medium group
Good_Strats <- bind_rows(
  good_strat1_prob %>% mutate(Good_Prob = "0.0–0.25"),
  good_strat2_prob %>% mutate(Good_Prob = "0.25–0.5"),
  good_strat3_prob %>% mutate(Good_Prob = "0.5–0.6"),
  good_strat4_prob %>% mutate(Good_Prob = "0.6–0.7"),
  good_strat5_prob %>% mutate(Good_Prob = "0.7–0.8"),
  good_strat6_prob %>% mutate(Good_Prob = "0.8–0.9"),
  good_strat7_prob %>% mutate(Good_Prob = "0.9–1.0")
) %>%
  pivot_longer(c(QD,FS,MQ,SOR,MQRankSum,ReadPosRankSum),
               names_to="Metric", values_to="Value")
Good_Strats$Metric <- factor(
  Good_Strats$Metric,
  levels = c("QD", "FS", "SOR", "MQ", "MQRankSum", "ReadPosRankSum")
)

Annotation_Metrics_Good_Probs_Stratification <- ggplot(Good_Strats, aes(Good_Prob, Value, fill=Good_Prob)) +
  geom_boxplot(outlier.size=0.3) +
  geom_hline(data = GATK_Thresholds,
             aes(yintercept = Threshold, group = Metric),
             color = "red",
             linetype = "dashed",
             linewidth = 1) +
  facet_wrap(~Metric, scales="free") +
  theme_gray(base_size = 14) +
  theme(
    plot.title = element_text(colour = "black", size = 16, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 13, hjust = 0.5),
    axis.title.x = element_text(colour = "black", size = 12, face = "bold"),
    axis.title.y = element_text(colour = "black", size = 12, face = "bold"),
    axis.text.x = element_text(colour = "black", size = 9, face = "bold", angle = 45, hjust = 1),
    axis.text.y = element_text(colour = "black", size = 9, face = "bold"),
    strip.text = element_text(size=14, face="bold"),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 12)
  )
Annotation_Metrics_Good_Probs_Stratification

png("./Figures/Good_Probs_Stratification_K5_Lentil_SNPs.png", width = 4000, height = 2500, res = 300)
Annotation_Metrics_Good_Probs_Stratification
dev.off()


## Stratify medium variants
medium_strat1_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Medium" &
           GMM_K5_Med >= 0.0 & GMM_K5_Med <= 0.25)
medium_strat2_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Medium" &
           GMM_K5_Med >= 0.25 & GMM_K5_Med <= 0.5)
medium_strat3_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Medium" &
           GMM_K5_Med >= 0.5 & GMM_K5_Med <= 0.6)
medium_strat4_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Medium" &
           GMM_K5_Med >= 0.6 & GMM_K5_Med <= 0.7)
medium_strat5_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Medium" &
           GMM_K5_Med >= 0.7 & GMM_K5_Med <= 0.8)
medium_strat6_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Medium" &
           GMM_K5_Med >= 0.8 & GMM_K5_Med <= 0.9)
medium_strat7_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Medium" &
           GMM_K5_Med >= 0.9)
## Check metrics
medium_strat1_summary	<- medium_strat1_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(medium_strat1_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1    16  23.9  7.27 0.648  48.3      1.14          0.284


sum(medium_strat1_prob$HF_Violations)
#[1] 5

medium_strat2_summary	<- medium_strat2_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(medium_strat2_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1   573  13.3  7.41  1.69  41.9    -0.082          0.209
sum(medium_strat2_prob$HF_Violations)
#[1] 284

medium_strat3_summary	<- medium_strat3_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(medium_strat3_summary)
#A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1  5978  5.86  5.52  1.52  44.0    -0.967          0.166
sum(medium_strat3_prob$HF_Violations)
#[1] 2596

medium_strat4_summary	<- medium_strat4_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(medium_strat4_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1  7654  5.76  5.10  1.40  44.2    -0.967          0.126
sum(medium_strat4_prob$HF_Violations)
#[1] 3354

medium_strat5_summary	<- medium_strat5_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(medium_strat5_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1 12843  5.35  4.08  1.20  45.0     -1.16          0.108
sum(medium_strat5_prob$HF_Violations)
#[1] 5384

medium_strat6_summary	<- medium_strat6_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(medium_strat6_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1 33009  5.16  2.69 0.892  44.3     -1.11          0.138
sum(medium_strat6_prob$HF_Violations)
#[1] 14415

medium_strat7_summary	<- medium_strat7_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(medium_strat7_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1 107180  17.7  2.93 0.695  44.1         0          0.176
sum(medium_strat7_prob$HF_Violations)
#[1] 42350

## Analyse variant context annotations across the medium group
Medium_Strats <- bind_rows(
  medium_strat1_prob %>% mutate(Medium_Prob = "0.0–0.25"),
  medium_strat2_prob %>% mutate(Medium_Prob = "0.25–0.5"),
  medium_strat3_prob %>% mutate(Medium_Prob = "0.5–0.6"),
  medium_strat4_prob %>% mutate(Medium_Prob = "0.6–0.7"),
  medium_strat5_prob %>% mutate(Medium_Prob = "0.7–0.8"),
  medium_strat6_prob %>% mutate(Medium_Prob = "0.8–0.9"),
  medium_strat7_prob %>% mutate(Medium_Prob = "0.9–1.0")
) %>%
  pivot_longer(c(QD,FS,MQ,SOR,MQRankSum,ReadPosRankSum),
               names_to="Metric", values_to="Value")
Medium_Strats$Metric <- factor(
  Medium_Strats$Metric,
  levels = c("QD", "FS", "SOR", "MQ", "MQRankSum", "ReadPosRankSum")
)

Annotation_Metrics_Medium_Probs_Stratification <- ggplot(Medium_Strats, aes(Medium_Prob, Value, fill=Medium_Prob)) +
  geom_boxplot(outlier.size=0.3) +
  geom_hline(data = GATK_Thresholds,
             aes(yintercept = Threshold, group = Metric),
             color = "red",
             linetype = "dashed",
             linewidth = 1) +
  facet_wrap(~Metric, scales="free") +
  theme_gray(base_size = 14) +
  theme(
    plot.title = element_text(colour = "black", size = 16, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 13, hjust = 0.5),
    axis.title.x = element_text(colour = "black", size = 12, face = "bold"),
    axis.title.y = element_text(colour = "black", size = 12, face = "bold"),
    axis.text.x = element_text(colour = "black", size = 9, face = "bold", angle = 45, hjust = 1),
    axis.text.y = element_text(colour = "black", size = 8, face = "bold"),
    strip.text = element_text(size=14, face="bold"),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 12)
  )
Annotation_Metrics_Medium_Probs_Stratification
png("./Figures/Medium_Probs_Stratification_K5_Lentil_SNPs.png", width = 4000, height = 2500, res = 300)
Annotation_Metrics_Medium_Probs_Stratification
dev.off()

## Stratify Low_MQ variants   # lentil: one block per low cluster (B. napus: one 'Bad' block)
lowmq_strat1_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Low_MQ" &
           GMM_K5_Low_MQ >= 0.0 & GMM_K5_Low_MQ <= 0.25)
lowmq_strat2_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Low_MQ" &
           GMM_K5_Low_MQ >= 0.25 & GMM_K5_Low_MQ <= 0.5)
lowmq_strat3_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Low_MQ" &
           GMM_K5_Low_MQ >= 0.5 & GMM_K5_Low_MQ <= 0.6)
lowmq_strat4_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Low_MQ" &
           GMM_K5_Low_MQ >= 0.6 & GMM_K5_Low_MQ <= 0.7)
lowmq_strat5_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Low_MQ" &
           GMM_K5_Low_MQ >= 0.7 & GMM_K5_Low_MQ <= 0.8)
lowmq_strat6_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Low_MQ" &
           GMM_K5_Low_MQ >= 0.8 & GMM_K5_Low_MQ <= 0.9)
lowmq_strat7_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Low_MQ" &
           GMM_K5_Low_MQ >= 0.9)

## Check metrics
lowmq_strat1_summary	<- lowmq_strat1_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(lowmq_strat1_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1    32  16.6  395.  7.74  37.0         0              0
sum(lowmq_strat1_prob$HF_Violations)
#[1] 76

lowmq_strat2_summary	<- lowmq_strat2_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(lowmq_strat2_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1     1  11.0     0  3.56  32.2     0.674         -0.674
sum(lowmq_strat2_prob$HF_Violations)
#[1] 2

lowmq_strat3_summary	<- lowmq_strat3_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(lowmq_strat3_summary)
# n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1   144  27.0     0 0.775  56.0         0          0.161
sum(lowmq_strat3_prob$HF_Violations)
#[1] 65

lowmq_strat4_summary	<- lowmq_strat4_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(lowmq_strat4_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1   115  23.6     0 0.799  56.1         0          0.157
sum(lowmq_strat4_prob$HF_Violations)
#[1] 24

lowmq_strat5_summary	<- lowmq_strat5_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(lowmq_strat5_summary)
#A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
  #1   139  27.2     0 0.825  55.6         0          0.099
sum(lowmq_strat5_prob$HF_Violations)
#[1] 71

lowmq_strat6_summary	<- lowmq_strat6_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(lowmq_strat6_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
  #1   256  24.1     0 0.892  55.4         0          0.151
sum(lowmq_strat6_prob$HF_Violations)
#[1] 144

lowmq_strat7_summary	<- lowmq_strat7_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )						
print(lowmq_strat7_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1 157051  11.7     0 0.693  40.2    -0.253          0.145
sum(lowmq_strat7_prob$HF_Violations)
#[1] 83089

## Analyse variant context annotations across the medium group
LowMQ_Strats <- bind_rows(
  lowmq_strat1_prob %>% mutate(LowMQ_Prob = "0.0–0.25"),
  lowmq_strat2_prob %>% mutate(LowMQ_Prob = "0.25–0.5"),
  lowmq_strat3_prob %>% mutate(LowMQ_Prob = "0.5–0.6"),
  lowmq_strat4_prob %>% mutate(LowMQ_Prob = "0.6–0.7"),
  lowmq_strat5_prob %>% mutate(LowMQ_Prob = "0.7–0.8"),
  lowmq_strat6_prob %>% mutate(LowMQ_Prob = "0.8–0.9"),
  lowmq_strat7_prob %>% mutate(LowMQ_Prob = "0.9–1.0")
) %>%
  pivot_longer(c(QD,FS,MQ,SOR,MQRankSum,ReadPosRankSum),
               names_to="Metric", values_to="Value")
LowMQ_Strats$Metric <- factor(
  LowMQ_Strats$Metric,
  levels = c("QD", "FS", "SOR", "MQ", "MQRankSum", "ReadPosRankSum")
)

Annotation_Metrics_LowMQ_Probs_Stratification <- ggplot(LowMQ_Strats, aes(LowMQ_Prob, Value, fill=LowMQ_Prob)) +
  geom_boxplot(outlier.size=0.3) +
  geom_hline(data = GATK_Thresholds,
             aes(yintercept = Threshold, group = Metric),
             color = "red",
             linetype = "dashed",
             linewidth = 1) +
  facet_wrap(~Metric, scales="free") +
  theme_gray(base_size = 14) +
  theme(
    plot.title = element_text(colour = "black", size = 16, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 13, hjust = 0.5),
    axis.title.x = element_text(colour = "black", size = 12, face = "bold"),
    axis.title.y = element_text(colour = "black", size = 12, face = "bold"),
    axis.text.x = element_text(colour = "black", size = 9, face = "bold", angle = 45, hjust = 1),
    axis.text.y = element_text(colour = "black", size = 8, face = "bold"),
    strip.text = element_text(size=14, face="bold"),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 12)
  )
Annotation_Metrics_LowMQ_Probs_Stratification
png("./Figures/LowMQ_Probs_Stratification_K5_Lentil_SNPs.png", width = 4000, height = 2500, res = 300)
Annotation_Metrics_LowMQ_Probs_Stratification
dev.off()

## Stratify Bad_LowQD variants   # lentil: one block per low cluster (B. napus: one 'Bad' block)
badqd_strat1_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Bad_LowQD" &
           GMM_K5_Bad_LowQD >= 0.0 & GMM_K5_Bad_LowQD <= 0.25)
badqd_strat2_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Bad_LowQD" &
           GMM_K5_Bad_LowQD >= 0.25 & GMM_K5_Bad_LowQD <= 0.5)
badqd_strat3_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Bad_LowQD" &
           GMM_K5_Bad_LowQD >= 0.5 & GMM_K5_Bad_LowQD <= 0.6)
badqd_strat4_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Bad_LowQD" &
           GMM_K5_Bad_LowQD >= 0.6 & GMM_K5_Bad_LowQD <= 0.7)
badqd_strat5_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Bad_LowQD" &
           GMM_K5_Bad_LowQD >= 0.7 & GMM_K5_Bad_LowQD <= 0.8)
badqd_strat6_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Bad_LowQD" &
           GMM_K5_Bad_LowQD >= 0.8 & GMM_K5_Bad_LowQD <= 0.9)
badqd_strat7_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Bad_LowQD" &
           GMM_K5_Bad_LowQD >= 0.9)

## Check metrics
badqd_strat1_summary	<- badqd_strat1_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(badqd_strat1_summary)
#A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1    12  6.68  7.54  1.50  45.2    -0.835           3.34
sum(badqd_strat1_prob$HF_Violations)
#[1] 10

badqd_strat2_summary	<- badqd_strat2_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(badqd_strat2_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1   586  12.3  7.55  1.89  40.1    -0.135          0.156
sum(badqd_strat2_prob$HF_Violations)
#[1] 338

badqd_strat3_summary	<- badqd_strat3_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(badqd_strat3_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1  6319  6.02  6.94  1.75  42.7    -0.967          0.157
sum(badqd_strat3_prob$HF_Violations)
#[1] 3974

badqd_strat4_summary	<- badqd_strat4_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(badqd_strat4_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1  6806  6.28  7.35  1.91  42.7    -0.967           0.14
sum(badqd_strat4_prob$HF_Violations)
#[1] 4405

badqd_strat5_summary	<- badqd_strat5_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(badqd_strat5_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1  8129   6.2  8.02  2.01  42.8    -0.967          0.105
sum(badqd_strat5_prob$HF_Violations)
#[1] 5355

badqd_strat6_summary	<- badqd_strat6_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(badqd_strat6_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1 12899  5.79  8.87  2.25  43.3     -1.07          0.124
sum(badqd_strat6_prob$HF_Violations)
#[1] 8655

badqd_strat7_summary	<- badqd_strat7_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )						
print(badqd_strat7_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1 47914  4.86  11.5  2.29  45.2     -1.28          0.126
sum(badqd_strat7_prob$HF_Violations)
#[1] 30677

## Analyse variant context annotations across the medium group
BadQD_Strats <- bind_rows(
  badqd_strat1_prob %>% mutate(BadQD_Prob = "0.0–0.25"),
  badqd_strat2_prob %>% mutate(BadQD_Prob = "0.25–0.5"),
  badqd_strat3_prob %>% mutate(BadQD_Prob = "0.5–0.6"),
  badqd_strat4_prob %>% mutate(BadQD_Prob = "0.6–0.7"),
  badqd_strat5_prob %>% mutate(BadQD_Prob = "0.7–0.8"),
  badqd_strat6_prob %>% mutate(BadQD_Prob = "0.8–0.9"),
  badqd_strat7_prob %>% mutate(BadQD_Prob = "0.9–1.0")
) %>%
  pivot_longer(c(QD,FS,MQ,SOR,MQRankSum,ReadPosRankSum),
               names_to="Metric", values_to="Value")
BadQD_Strats$Metric <- factor(
  BadQD_Strats$Metric,
  levels = c("QD", "FS", "SOR", "MQ", "MQRankSum", "ReadPosRankSum")
)

Annotation_Metrics_BadQD_Probs_Stratification <- ggplot(BadQD_Strats, aes(BadQD_Prob, Value, fill=BadQD_Prob)) +
  geom_boxplot(outlier.size=0.3) +
  geom_hline(data = GATK_Thresholds,
             aes(yintercept = Threshold, group = Metric),
             color = "red",
             linetype = "dashed",
             linewidth = 1) +
  facet_wrap(~Metric, scales="free") +
  theme_gray(base_size = 14) +
  theme(
    plot.title = element_text(colour = "black", size = 16, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 13, hjust = 0.5),
    axis.title.x = element_text(colour = "black", size = 12, face = "bold"),
    axis.title.y = element_text(colour = "black", size = 12, face = "bold"),
    axis.text.x = element_text(colour = "black", size = 9, face = "bold", angle = 45, hjust = 1),
    axis.text.y = element_text(colour = "black", size = 8, face = "bold"),
    strip.text = element_text(size=14, face="bold"),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 12)
  )
Annotation_Metrics_BadQD_Probs_Stratification
png("./Figures/BadLowQD_Probs_Stratification_K5_Lentil_SNPs.png", width = 4000, height = 2500, res = 300)
Annotation_Metrics_BadQD_Probs_Stratification
dev.off()

## Stratify Bad_StrandBias variants   # lentil: one block per low cluster (B. napus: one 'Bad' block)
badsb_strat1_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Bad_StrandBias" &
           GMM_K5_Bad_StrandBias >= 0.0 & GMM_K5_Bad_StrandBias <= 0.25)
badsb_strat2_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Bad_StrandBias" &
           GMM_K5_Bad_StrandBias >= 0.25 & GMM_K5_Bad_StrandBias <= 0.5)
badsb_strat3_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Bad_StrandBias" &
           GMM_K5_Bad_StrandBias >= 0.5 & GMM_K5_Bad_StrandBias <= 0.6)
badsb_strat4_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Bad_StrandBias" &
           GMM_K5_Bad_StrandBias >= 0.6 & GMM_K5_Bad_StrandBias <= 0.7)
badsb_strat5_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Bad_StrandBias" &
           GMM_K5_Bad_StrandBias >= 0.7 & GMM_K5_Bad_StrandBias <= 0.8)
badsb_strat6_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Bad_StrandBias" &
           GMM_K5_Bad_StrandBias >= 0.8 & GMM_K5_Bad_StrandBias <= 0.9)
badsb_strat7_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Bad_StrandBias" &
           GMM_K5_Bad_StrandBias >= 0.9)

## Check metrics
badsb_strat1_summary	<- badsb_strat1_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(badsb_strat1_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1   744  12.3  176.  7.73  41.9     -1.15              0
sum(badsb_strat1_prob$HF_Violations)
#[1] 1660

badsb_strat2_summary	<- badsb_strat2_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(badsb_strat2_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1   899  15.0  26.5  2.83  44.4    -0.366          0.085
sum(badsb_strat2_prob$HF_Violations)
#[1] 1174

badsb_strat3_summary	<- badsb_strat3_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(badsb_strat3_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1  2857  14.0  15.4  2.78  42.3    -0.592          0.115
sum(badsb_strat3_prob$HF_Violations)
#[1] 2520

badsb_strat4_summary	<- badsb_strat4_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(badsb_strat4_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1  3038  14.8  14.5  2.79  42.2    -0.674          0.078
sum(badsb_strat4_prob$HF_Violations)
#[1] 2712

badsb_strat5_summary	<- badsb_strat5_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(badsb_strat5_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1  3142  14.7  18.3  2.80  43.1    -0.674           0.12
sum(badsb_strat5_prob$HF_Violations)
#[1] 2907

badsb_strat6_summary	<- badsb_strat6_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(badsb_strat6_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1  4346  14.9  21.2  2.92  43.8    -0.694          0.124
sum(badsb_strat6_prob$HF_Violations)
#[1] 4317

badsb_strat7_summary	<- badsb_strat7_prob %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )						
print(badsb_strat7_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1 43273  16.5  33.5  3.44  42.8    -0.917          0.078
sum(badsb_strat7_prob$HF_Violations)
#[1] 51539

## Analyse variant context annotations across the medium group
BadSB_Strats <- bind_rows(
  badsb_strat1_prob %>% mutate(BadSB_Prob = "0.0–0.25"),
  badsb_strat2_prob %>% mutate(BadSB_Prob = "0.25–0.5"),
  badsb_strat3_prob %>% mutate(BadSB_Prob = "0.5–0.6"),
  badsb_strat4_prob %>% mutate(BadSB_Prob = "0.6–0.7"),
  badsb_strat5_prob %>% mutate(BadSB_Prob = "0.7–0.8"),
  badsb_strat6_prob %>% mutate(BadSB_Prob = "0.8–0.9"),
  badsb_strat7_prob %>% mutate(BadSB_Prob = "0.9–1.0")
) %>%
  pivot_longer(c(QD,FS,MQ,SOR,MQRankSum,ReadPosRankSum),
               names_to="Metric", values_to="Value")
BadSB_Strats$Metric <- factor(
  BadSB_Strats$Metric,
  levels = c("QD", "FS", "SOR", "MQ", "MQRankSum", "ReadPosRankSum")
)

Annotation_Metrics_BadSB_Probs_Stratification <- ggplot(BadSB_Strats, aes(BadSB_Prob, Value, fill=BadSB_Prob)) +
  geom_boxplot(outlier.size=0.3) +
  geom_hline(data = GATK_Thresholds,
             aes(yintercept = Threshold, group = Metric),
             color = "red",
             linetype = "dashed",
             linewidth = 1) +
  facet_wrap(~Metric, scales="free") +
  theme_gray(base_size = 14) +
  theme(
    plot.title = element_text(colour = "black", size = 16, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 13, hjust = 0.5),
    axis.title.x = element_text(colour = "black", size = 12, face = "bold"),
    axis.title.y = element_text(colour = "black", size = 12, face = "bold"),
    axis.text.x = element_text(colour = "black", size = 9, face = "bold", angle = 45, hjust = 1),
    axis.text.y = element_text(colour = "black", size = 8, face = "bold"),
    strip.text = element_text(size=14, face="bold"),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 12)
  )
Annotation_Metrics_BadSB_Probs_Stratification
png("./Figures/BadStrandBias_Probs_Stratification_K5_Lentil_SNPs.png", width = 4000, height = 2500, res = 300)
Annotation_Metrics_BadSB_Probs_Stratification
dev.off()

### Prepare the training data set

## Filter good variants
VQSR_training_good <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Good" & GMM_K5_Good >= 0.8)

## Filter medium variants
VQSR_training_medium <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Medium" & GMM_K5_Med >= 0.7)

## Summary: good
VQSR_training_good_summary	<- VQSR_training_good %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )						
print(VQSR_training_good_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1 51539  29.0  1.36 0.634    60         0          0.116

## Summary: medium
VQSR_training_medium_summary	<- VQSR_training_medium %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQ,MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )						
print(VQSR_training_medium_summary)
# A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1 153032  12.5  2.96   0.8  44.2    -0.385          0.158

# Create a simple table for GATK to select good variants
VQSR_training_variants_good <- VQSR_training_good %>%
  select(VariantID)

# create BED file for good
VQSR_training_good_coords <- VQSR_training_variants_good %>%
  separate(VariantID, into=c("chr","pos"), sep="_") %>%
  select(chr,pos) %>%
  arrange(chr, as.numeric(pos))

# Save as BED
write.table(VQSR_training_good_coords, "./TRAINING/VQSR_training_SNP_good_Lentil.txt",
            sep="\t", row.names=FALSE, col.names=FALSE, quote=FALSE)

# Create a simple table for GATK to select medium variants
VQSR_training_variants_medium <- VQSR_training_medium %>%
  select(VariantID)

# create BED file for good
VQSR_training_medium_coords <- VQSR_training_variants_medium %>%
  separate(VariantID, into=c("chr","pos"), sep="_") %>%
  select(chr,pos) %>%
  arrange(chr, as.numeric(pos))


# Save as BED
write.table(VQSR_training_medium_coords, "./TRAINING/VQSR_training_SNP_medium_Lentil.txt",
            sep="\t", row.names=FALSE, col.names=FALSE, quote=FALSE)


## lentil: alternative Medium training set at GMM probability >= 0.9
# The Medium probability stratification showed two groups within the Medium cluster:
#   - 0.9–1.0 (n = 107,180): median QD 17.7, FS 2.93, SOR 0.695, MQ 44.1
#   - 0.5–0.9 (n = 59,484):  median QD ~5–6, i.e. close to the Bad_LowQD cluster (QD 5.29)
# With the lab cut-off (>= 0.7), 45,852 of the 153,032 Medium training SNPs (30%) come from the
# low-QD 0.7–0.9 bins. Raising the cut-off to 0.9 keeps a more consistent Medium set (107,180 SNPs).
# The >= 0.7 set above is kept unchanged; which one is used for VQSR is to be decided.
VQSR_training_medium_09 <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Medium" & GMM_K5_Med >= 0.9)

VQSR_training_medium_09_summary <- VQSR_training_medium_09 %>%
  summarise(n = n(), across(c(QD, FS, SOR, MQ, MQRankSum, ReadPosRankSum), \(x) median(x, na.rm = TRUE)))
print(VQSR_training_medium_09_summary)
#A tibble: 1 × 7
#n    QD    FS   SOR    MQ MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1 107180  17.7  2.93 0.695  44.1         0          0.176

VQSR_training_medium_09_coords <- VQSR_training_medium_09 %>%
  select(VariantID) %>%
  separate(VariantID, into = c("chr", "pos"), sep = "_") %>%
  select(chr, pos) %>%
  arrange(chr, as.numeric(pos))
write.table(VQSR_training_medium_09_coords, "./TRAINING/VQSR_training_SNP_medium_p09_Lentil.txt",
            sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)

list.files("TRAINING")
## Record R and package versions used in this script (lentil)
writeLines(capture.output(sessionInfo()), "sessionInfo_Clustering_Round1_Lentil_SNPs.txt")

# Short table of the main packages and their versions
pkgs <- c("VariantAnnotation", "dplyr", "ggplot2", "cluster", "factoextra", "tibble", "ClusterR",
          "tidyr", "ComplexHeatmap", "RColorBrewer", "purrr", "scales", "ggrepel", "mclust",
          "circlize", "paletteer", "nnet", "ggalluvial", "viridisLite", "cowplot")
pkg_versions <- data.frame(package = pkgs,
                           version = sapply(pkgs, function(p) as.character(packageVersion(p))),
                           row.names = NULL)
pkg_versions <- rbind(data.frame(package = "R", version = paste(R.version$major, R.version$minor, sep = ".")),
                      pkg_versions)
print(pkg_versions)
write.table(pkg_versions, "package_versions_Clustering_Round1_Lentil_SNPs.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)
# package version
#1                  R   4.6.1
#2  VariantAnnotation  1.59.4
#3              dplyr   1.2.1
#4            ggplot2   4.0.5
#5            cluster 2.1.8.3
#6         factoextra   2.2.0
#7             tibble   3.3.1
#8           ClusterR   1.3.7
#9              tidyr   1.3.2
#10    ComplexHeatmap  2.30.0
#11      RColorBrewer   1.1.3
#12             purrr   1.2.2
#13            scales   1.4.0
#14           ggrepel   0.9.8
#15            mclust   6.1.4
#16          circlize  0.4.18
#17         paletteer   1.7.1
#18              nnet  7.3.21
#19        ggalluvial  0.12.6
#20       viridisLite   0.4.3
#21           cowplot   1.2.0

save.image("lentil_snps_session_final.RData")


