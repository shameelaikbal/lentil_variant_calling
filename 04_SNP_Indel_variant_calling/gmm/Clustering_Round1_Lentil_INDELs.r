### R Script 
### InDel Variant Calling in a Brassica napus minicore collection
### Author: Thomas Bergmann
### Adapted for lentils: Shameela PM
setwd("/path/to/VCF")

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

### Set path
setwd("PATH/TO/VCF")

#####################################################################
############################ PART 1 #################################
#####################################################################

### Load and prepare data

# Read the two VCF sets
Clustering_Subset <- read.table("./Lentil_238.merged.raw.INDELs.SUBSET.round1.annotations.tsv", header=TRUE, sep="\t")

## Prepare data
Clustering_Subset <- Clustering_Subset %>%
	mutate(log_FS = log(FS + 1), 
		VariantID = paste(CHROM, POS, sep = "_")) %>%
	select(VariantID, CHROM, POS, QD, FS, SOR, MQ, MQRankSum, ReadPosRankSum, log_FS)

		
## Create data frame for plotting indel distribution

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

# Function to plot global distribution in both sets
plot_global_density <- function(data, var, breaks, limits, label, show_legend = TRUE) {
	ggplot(data, aes(x = !!sym(var))) +
	geom_density(alpha = 0.6, linewidth = 1, color="#00BFC4", fill="#00BFC4") +
	labs(title ="",
		x = paste(label), 
		y = "Density") +
	scale_y_continuous(expand=c(0,0))+
	scale_x_continuous(expand=c(0,0), breaks=breaks, limits=limits)+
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
		legend.text  = element_text(size = 14,face = "bold"),
		plot.title.position = "plot")
}

# Plot QD context annotation for all sets
QD_Plot_Global <- plot_global_density(Clustering_Subset, "QD", QD_breaks, QD_limits, "QualByDepth [QD]", show_legend = TRUE)
FS_Plot_Global <- plot_global_density(Clustering_Subset, "log_FS", logFS_breaks, logFS_limits, "log(FisherStrand) [FS]", show_legend = FALSE)
SOR_Plot_Global <- plot_global_density(Clustering_Subset, "SOR", SOR_breaks, SOR_limits, "StrandOddsRatio [SOR]", show_legend = FALSE)
MQRS_Plot_Global <- plot_global_density(Clustering_Subset, "MQRankSum", MQRS_breaks, MQRS_limits, "MQRankSum [MQRS]", show_legend = FALSE)
RPRS_Plot_Global <- plot_global_density(Clustering_Subset, "ReadPosRankSum", RPRS_breaks, RPRS_limits, "ReadPosRankSum [RPRS]", show_legend = FALSE)

## Combine in one plot
Global_Distribution_Plots <- cowplot::plot_grid(QD_Plot_Global, FS_Plot_Global, SOR_Plot_Global,
												MQRS_Plot_Global,RPRS_Plot_Global,
												nrow=3, ncol=2, align="hv", scale = 0.9,
												labels = c("AUTO"), label_size = 24)
png("./Figures/Global_INDEL_Distribution_Plots_lentil.png", width=4000, height=4500, res=300)
Global_Distribution_Plots
dev.off()

### Variant Context Annotation Clustering
## Retrieve some summary statistics

# Label according to hard filtering
Clustering_Subset <- Clustering_Subset %>%
						mutate(PASS = !(
								(QD < 2.0 & !is.na(QD)) | 
								(FS > 200.0 & !is.na(FS)) |
								(SOR > 3.0 & !is.na(SOR)) |
								(MQRankSum < -12.5 & !is.na(MQRankSum)) |
								(ReadPosRankSum < -20 & !is.na(ReadPosRankSum))
									)
								)

Clustering_Subset <- Clustering_Subset %>%
	mutate(row_id = seq_len(nrow(Clustering_Subset)))

table(Clustering_Subset$PASS)
#FALSE   TRUE 
#95618 587219 

mean(Clustering_Subset$PASS) * 100
# Hard filtering passing rate is ~ 85.99%

## Calculate average annotation metrics

# Summary for Subset
Subset_Summary <- Clustering_Subset %>%
	summarise(across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum), \(x) median(x, na.rm = TRUE)))
Subset_Summary
#QD FS   SOR MQRankSum ReadPosRankSum
#1 22.61  0 1.074    -0.328            0.1

# Summary for Subset PASS
Subset_Pass_Summary <- Clustering_Subset %>%
	filter(PASS == TRUE) %>%
	summarise(across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum), \(x) median(x, na.rm = TRUE)))
Subset_Pass_Summary
#QD FS   SOR MQRankSum ReadPosRankSum
#1 23.78  0 0.941     -0.21          0.109

# Summary for Subset FAIL
Subset_Fail_Summary <- Clustering_Subset %>%
	filter(PASS == FALSE) %>%
	summarise(across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum), \(x) median(x, na.rm = TRUE)))
Subset_Fail_Summary
#QD    FS   SOR MQRankSum ReadPosRankSum
#1 10.44 6.317 3.611    -0.967              0

## Calculate relationships among context annotations

# Pearson's Correlations
cor_matrix_subset <- Clustering_Subset %>%
  select(QD, FS, SOR, MQRankSum, ReadPosRankSum) %>%
  cor(use="pairwise.complete.obs")

## Plot the metrics across the subsets

# Subset data frame with new category for plotting
plot_Subset <- Clustering_Subset %>%
			mutate(Category = case_when(
			PASS == TRUE ~ "PASS",
			PASS == FALSE ~ "FAIL",
			TRUE ~ "NA"))
table(plot_Subset$Category)
#FAIL   PASS 
#95618 587219 
		
#####################################################################
############################ PART 2 #################################
#####################################################################

## Principal Component Analysis (PCA)
set.seed(123)

# Scale the features (Z-score normalization)
scaled_Subset <- scale(Clustering_Subset[, c("QD", "FS", "SOR", "MQRankSum", "ReadPosRankSum")])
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
		   SOR_scaled = SOR.y,
		   MQRankSum_scaled = MQRankSum.y,
		   ReadPosRankSum_scaled = ReadPosRankSum.y,
		   QD = QD.x,
		   FS = FS.x,
		   SOR = SOR.x,
		   MQRankSum = MQRankSum.x,
		   ReadPosRankSum = ReadPosRankSum.x) %>%
	select(row_id, VariantID, hardfiltered,
		   QD, FS, SOR, MQRankSum, ReadPosRankSum, 
		   QD_scaled, FS_scaled, SOR_scaled,
		   MQRankSum_scaled, ReadPosRankSum_scaled)

# Create a subset of subsets for PCA - aim at ~100k variants with complete annotation profiles
Subset_idx <- sample(1:nrow(Clustering_Subset), 130000)

PCA_Subset <- na.omit(Clustering_Subset[Subset_idx, ])

# Select scaled annotation columns for PCA
Annotations <- c("QD_scaled", "FS_scaled", "SOR_scaled", "MQRankSum_scaled", "ReadPosRankSum_scaled")
		 
# Check NAs
colSums(is.na(PCA_Subset[, Annotations]))	 
					 
# Run PCA on normalized data (six annotations)
PCA_res5_Subset <- prcomp(PCA_Subset[, Annotations], 
				  center = FALSE, scale. = FALSE)

# Scree Plots
Scree_Plot_Subset <- fviz_eig(PCA_res5_Subset,
	addlabels=TRUE, hjust = 0.5, ylim = c(0,50),
	main = paste0("Clustering Subset (Sampled: n = ", format(nrow(PCA_Subset), big.mark = ","), ")"),   # lentil: n from data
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

png("./Figures/Scree_Plot_INDELS_Annotations_lentils.png", width=2500, height=2000, res=300)
Scree_Plot_Subset
dev.off()

# Create loading plots
Biplot_5Annos_Subset_PC1_PC2 <- fviz_pca_var(PCA_res5_Subset, axes = c(1,2),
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

Biplot_5Annos_Subset_PC1_PC3 <- fviz_pca_var(PCA_res5_Subset, axes = c(1,3),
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

Biplot_5Annos_Subset_PC2_PC3 <- fviz_pca_var(PCA_res5_Subset, axes = c(2,3),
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


Biplots_5Annotations_Subset <- cowplot::plot_grid(Biplot_5Annos_Subset_PC1_PC2, Biplot_5Annos_Subset_PC2_PC3,
												      Biplot_5Annos_Subset_PC1_PC3,
													  nrow=3, ncol=1, align="hv", labels = c("A","B","C"),
													  label_size = 18, scale = 1)
png("./Figures/Biplots_INDELS_Annotations_Subset_lentils.png", width=2000, height=3500, res=300)
Biplots_5Annotations_Subset
dev.off()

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
png("./Figures/Heatmap_Correlation_Annotations_Lentil_INDELs.png", width = 3000, height = 2500, res = 350)
draw(cor_matrix_heatmap_subset)
dev.off()

#####################################################################
############################ PART 3 #################################
#####################################################################

### Gaussian-Mixture Model-based Clustering

## GATK hard filter thresholds
GATK_Thresholds_List <- list(
  QD  = 2,
  FS  = 200,
  SOR = 3,
  MQRankSum = -12.5,
  ReadPosRankSum = -20
)

# Function to calculate HF violations
count_hf_violations <- function(df, thresholds) {
  df %>%
    rowwise() %>%
    mutate(
      HF_Violations = sum(
        QD < thresholds$QD,
        FS > thresholds$FS,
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
  select(QD_scaled, FS_scaled, SOR_scaled, MQRankSum_scaled, ReadPosRankSum_scaled)

# Identify opimal cluster number
Opt_GMM_Subset = Optimal_Clusters_GMM(Opt_Cluster_Subset, max_clusters = 10, criterion = "BIC", 
                               dist_mode = "maha_dist", seed_mode = "random_subset",
                               km_iter = 10, em_iter = 100, var_floor = 1e-10, 
                               plot_data = T)
			   
# Create data frames for plotting
GMM_DF_Subset <- data.frame(
  clusters = 1:length(Opt_GMM_Subset),
  BIC = Opt_GMM_Subset
)

GMM_deltaBIC_Subset <- bind_rows(
  data.frame(Clusters = 1:length(Opt_GMM_Subset), 
             BIC = Opt_GMM_Subset) %>%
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
  scale_y_continuous(labels = scales::label_number(big.mark=","), 
					breaks = seq(0,15000000, 2500000),
					limits=c(0,max(GMM_deltaBIC_Subset$Delta_BIC))) +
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
png("./Figures/DeltaBIC_Lentil_INDELs.png", width = 3000, height = 2000, res = 300)
DeltaBIC_SubsetPlot
dev.off()

## Set up the models and run them across the subsets 

# five cluster   # lentil: k = 5 (dBIC elbow at 4; k = 5 gives a clean Very_Good cluster and matches the B. napus INDEL sets)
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
#174677  90817  84923  38959  65689 

# Summarize metrics for K5
K5_GMM_Subset_Summary <- Clustering_Subset_Complete %>%
  group_by(GMM_K5) %>%
  summarise(across(QD:ReadPosRankSum, \(x) median(x, na.rm = TRUE)))  
print(K5_GMM_Subset_Summary)
# A tibble: 5 × 6
#GMM_K5    QD    FS   SOR MQRankSum ReadPosRankSum
#<fct>  <dbl> <dbl> <dbl>     <dbl>          <dbl>
#1 1      13.7   0    0.693     0              0.114
#2 2       6.13  3.03 0.991    -0.812          0.114
#3 3      27.8   3.73 0.771     0              0.157
#4 4      15.1  31.8  3.86     -0.842          0    
#5 5       5.76 10.9  2.32     -1.20           0 

table(Clustering_Subset_Complete$hardfiltered)
#Bad   Good 
#63590 391475 

# Summarize metrics for hard filtered
HF_Subset_Summary <- Clustering_Subset_Complete %>%
  group_by(hardfiltered) %>%
  summarise(across(QD:ReadPosRankSum, \(x) median(x, na.rm = TRUE)))  
print(HF_Subset_Summary)
# A tibble: 2 × 6
#hardfiltered    QD    FS   SOR MQRankSum ReadPosRankSum
#<chr>        <dbl> <dbl> <dbl>     <dbl>          <dbl>
#1 Bad           5.34 13.5  3.5      -0.967          0    
#2 Good         12.8   1.67 0.818    -0.223          0.109

# Label clusters
Clustering_Subset_Complete$GMM_K5 <- factor(
  Clustering_Subset_Complete$GMM_K5,
  levels = c(1, 2, 3, 4, 5),
  labels = c("FS0", "Good", "Very_Good", "Bad_StrandBias", "Medium")
)
# lentil: names set from the K5 medians (cluster numbers can change between runs - check the medians):
#   Very_Good      = QD ~27.8, FS ~3.7, SOR ~0.77, HF pass 0.981          (B. napus Very_Good: QD 30.1)
#   Good           = QD ~6.1, FS ~3.0, SOR ~0.99, MQRankSum ~-0.81          (B. napus Good: QD 8.83, low FS/SOR)
#   Medium         = QD ~5.8, FS ~10.9, SOR ~2.3, MQRankSum ~-1.2           (B. napus Medium: QD 11.6, FS 9.53, SOR 1.59)
#   FS0            = QD ~13.7, FS 0, SOR 0.693, MQ ~43.8 (not used; same pattern as the SNP Low_MQ cluster)
#   Bad_StrandBias = FS ~31.8, SOR ~3.9, HF pass 0.308 (not used)

## Add probabilities of GMM K5 to dataframe
# lentil: column number = cluster number from the labels above
Clustering_Subset_Complete$GMM_K5_Very_Good <- pred_GMM_K5_Subset$cluster_proba[, 3]
Clustering_Subset_Complete$GMM_K5_Good <- pred_GMM_K5_Subset$cluster_proba[, 2]
Clustering_Subset_Complete$GMM_K5_Med <- pred_GMM_K5_Subset$cluster_proba[, 5]
Clustering_Subset_Complete$GMM_K5_FS0 <- pred_GMM_K5_Subset$cluster_proba[, 1]
Clustering_Subset_Complete$GMM_K5_Bad_StrandBias <- pred_GMM_K5_Subset$cluster_proba[, 4]

## Illustrate variant flow with alluvial Plots

# Prepare dataframes
Subset_Alluvial_GMM <- Clustering_Subset_Complete %>%
  select(VariantID, hardfiltered, GMM_K5) %>%
  mutate(
    hardfiltered = factor(hardfiltered, levels = c("Good", "Bad")),
    GMM_K5 = factor(GMM_K5, levels = c("Very_Good", "Good", "Medium", "FS0", "Bad_StrandBias"))
  ) %>%
  dplyr::count(hardfiltered, GMM_K5, name = "freq")

Subset_Alluvial_GMM <- Subset_Alluvial_GMM %>%
  mutate(across(
    c(hardfiltered, GMM_K5),
    ~ factor(recode(.,
                    "Very_Good" = "Very_High",
                    "Good" = "High",
                    "Medium" = "Intermediate",
                    "FS0" = "Low (FS0)",
                    "Bad_StrandBias" = "Low (strand bias)",
                    "Bad" = "Low"
    ),
    levels = c("Very_High", "High", "Intermediate", "Low (FS0)", "Low (strand bias)", "Low"))
  ))

# Color palette
my_colors <- c(
  "Very_High"   = "#0E7175",
  "High" = "#08b6bd",
  "Intermediate"   = "#808BC5",
  "Low (FS0)" = "#E7B800",
  "Low (strand bias)" = "#E67AB5",
  "Low"   = "#ED773C"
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
  guides(fill = guide_legend(ncol = 1, title.position = "top")) +   # lentil: 6 classes, one column  
  scale_x_discrete(
    limits = c("hardfiltered", "GMM_K5"),
    labels = c("Hard Filters", "GMM (k = 5)")
  ) +
  scale_y_continuous(
    labels = scales::label_number(big.mark=","),
    #breaks = c(500000, 1000000, 1500000),
    limits = c(0, NA)   # lentil: upper limit from data (B. napus: 950000)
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
    legend.position = "right",   # lentil: numeric position ignored by newer ggplot2
    legend.direction = "vertical",
    legend.justification = "center",
    legend.title = element_text(face = "bold", color="black", size = 11),
    legend.text  = element_text(size = 10, color="black"),
    legend.background = element_blank(),
    legend.box.background = element_blank(),
    plot.margin = margin(t = 5, r = 5, b = 5, l = 5)
  )

### plot best model fit and alluvial plots together
Model_Output <- cowplot::plot_grid(DeltaBIC_SubsetPlot,
                                   Alluvial_Plot_Subset_Two_Comparison,
                                   nrow = 1, ncol = 2, align = "hv",
                                   rel_widths = c(1, 1.3),            # lentil: room for the legend
                                   scale = 0.99, labels = "AUTO", label_size = 24)

png("./Figures/Model_Output_INDEL.png", width=4500, height=2000, res=300)
Model_Output
dev.off()

#take the same random subset that was used for PCA
Clustering_Subset_PCA <- PCA_Subset %>%
  left_join(Clustering_Subset_Complete %>% select(VariantID, GMM_K5),
            by = "VariantID") %>%
  mutate(across(
    c(hardfiltered, GMM_K5),
    ~factor(recode(.,
                   "Very_Good" = "Very_High",
                   "Good" = "High",
                   "Medium" = "Intermediate",
                   "FS0" = "Low (FS0)",
                   "Bad_StrandBias" = "Low (strand bias)",
                   "Bad" = "Low"
    ),
    levels = c("Very_High", "High", "Intermediate", "Low (FS0)", "Low (strand bias)", "Low"))
  ))

# Biplots for k = 5 clustering

# Color palette
my_colors <- c(
  "Very_High"   = "#0E7175",
  "High" = "#08b6bd",
  "Intermediate"   = "#808BC5",
  "Low (FS0)" = "#E7B800",
  "Low (strand bias)" = "#E67AB5",
  "Low"   = "#ED773C"
)	

### ### GMM Clustering
Biplot_Ind_Var_K5_GMM_PC1_PC2 <- fviz_pca_biplot(PCA_res5_Subset, axes = c(1,2),
                                                 geom.ind = "point",
                                                 habillage = Clustering_Subset_PCA$GMM_K5,
                                                 addEllipses = TRUE,
                                                 ellipse.level = 0.95,
                                                 title = paste0("GMM [k = 5; n = ", format(nrow(Clustering_Subset_PCA), big.mark = ","), "]"),   # lentil: n from data; update k if changed
                                                 col.var="black",
                                                 palette = my_colors,
                                                 repel = TRUE,        # <-- Important!
                                                 labelsize = 3,       # reduce label size
                                                 pointsize = 1.5) +
  labs(color = "Variant Quality Class", shape = "Variant Quality Class", fill = "Variant Quality Class") +
  guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2), fill = guide_legend(nrow = 2)) +
  theme_gray(base_size = 14) +
  theme(
    plot.title = element_text(colour = "black", size = 16, face = "bold", hjust = 0.5),
    axis.title.x = element_text(colour = "black", size = 14, face = "bold"),
    axis.title.y = element_text(colour = "black", size = 14, face = "bold"),
    axis.text.x = element_text(colour = "black", size = 14, face = "bold"),
    axis.text.y = element_text(colour = "black", size = 14, face = "bold"),
    legend.position = "top",   # lentil: numeric position ignored by newer ggplot2
    legend.direction = "horizontal",
    legend.background = element_blank(),
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(size = 14))

Biplot_Ind_Var_K5_GMM_PC1_PC3 <- fviz_pca_biplot(PCA_res5_Subset, axes = c(1,3),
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

Biplot_Ind_Var_K5_GMM_PC2_PC3 <- fviz_pca_biplot(PCA_res5_Subset, axes = c(2,3),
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
  nrow = 3, ncol = 1, align = "v",     # lentil: "v" avoids blank space above B and C
  labels = c("A","B","C"), label_size = 20)
png("./Figures/Biplots_Var_Ind_GMM_Indels_lentils.png",  width=2800, height=4500, res=350)
print(Biplots_Var_Ind_HF_vs_GMM_Horizontal)
dev.off()

# check the correlation among the annotations and the probs
cor_vars <- Clustering_Subset_Complete %>%
  select(QD, FS, SOR, MQRankSum, ReadPosRankSum, GMM_K5_Very_Good, GMM_K5_Good, GMM_K5_Med, GMM_K5_FS0, GMM_K5_Bad_StrandBias) %>%
  cor(use="pairwise.complete.obs")

cor.test(Clustering_Subset_Complete$FS, Clustering_Subset_Complete$GMM_K5_Bad_StrandBias, alternative="greater", method="pearson", conf.level = 0.95)
#Pearson's product-moment correlation

#data:  Clustering_Subset_Complete$FS and Clustering_Subset_Complete$GMM_K5_Bad_StrandBias
#t = 605.12, df = 455063, p-value < 2.2e-16
#alternative hypothesis: true correlation is greater than 0
#95 percent confidence interval:
# 0.666388 1.000000
#sample estimates:
 #     cor 
#0.6677413 

cor.test(Clustering_Subset_Complete$SOR, Clustering_Subset_Complete$GMM_K5_Bad_StrandBias, alternative="greater", method="pearson", conf.level = 0.95)
#Pearson's product-moment correlation

#data:  Clustering_Subset_Complete$SOR and Clustering_Subset_Complete$GMM_K5_Bad_StrandBias
#t = 550.77, df = 455063, p-value < 2.2e-16
#alternative hypothesis: true correlation is greater than 0
#95 percent confidence interval:
# 0.6309744 1.0000000
#sample estimates:
  #    cor 
#0.6324397

coul <- circlize::colorRamp2(c(1,0.5,0,-0.5,-1),c("#172869FF","#088BBEFF","#F1F4EEFF","#E9A17CFF","#803233FF"))

cor_vars_heatmap <- Heatmap(cor_vars, col=coul,
                            show_row_names=TRUE,
                            row_dend_width=unit(4,"cm"),
                            column_dend_height=unit(1,"cm"),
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
                                sprintf("%.2f", cor_vars[i, j]),  # format numbers (2 decimals)
                                x, y,
                                gp = gpar(fontsize = 8, fontface = "bold", col = "black")
                              )
                            }
)
cor_vars_heatmap
png("./Figures/Heatmap_Correlation_Annotations_Probs_K5_Lentil_INDELs.png", width = 3000, height = 2500, res = 350)
draw(cor_vars_heatmap)
dev.off()

Clustering_Subset_Complete$GMM_K5 <- factor(
  Clustering_Subset_Complete$GMM_K5,
  levels = c("Very_Good", "Good", "Medium", "FS0", "Bad_StrandBias")
)

## Run a multinomial/ordinal logistic regression to identify the features 
model <- multinom(GMM_K5 ~ QD + FS + SOR + MQRankSum + ReadPosRankSum, data = Clustering_Subset_Complete, Hess=TRUE)
# weights:  35 (24 variable)
#initial  value 732398.863624 
#iter  10 value 537378.448370
#iter  20 value 466745.597359
#iter  30 value 172340.626520
#iter  40 value 95674.776970
##iter  50 value 84335.671341
#iter  60 value 83464.558902
#final  value 83123.936377 
#converged

summary(model)
#Call:
# multinom(formula = GMM_K5 ~ QD + FS + SOR + MQRankSum + ReadPosRankSum, 
#           data = Clustering_Subset_Complete, Hess = TRUE)

#Coefficients:
#  (Intercept)          QD         FS         SOR  MQRankSum
#Good            11.3693415 -0.58562651 -0.5569973 -0.03369876 -0.5984536
#Medium           0.8172961 -0.62229969  0.5673333  2.17245852 -0.8313828
#FS0             13.7943911 -0.32416966 -5.0504400 -0.85623676 -0.2763710
#Bad_StrandBias -17.9069400 -0.05054396  0.9612312  3.68164439 -0.5112689
#ReadPosRankSum
#Good              -0.25275729
#Medium            -0.36296739
#FS0               -0.19121736
#Bad_StrandBias     0.07804246

#Std. Errors:
 ## (Intercept)          QD          FS        SOR   MQRankSum
#Good            0.05956849 0.002864697 0.005598328 0.01476541 0.009725393
#Medium          0.06759139 0.003260829 0.005389411 0.01957767 0.011739911
#FS0             0.05938773 0.001884912 0.020308487 0.01520743 0.010872925
#Bad_StrandBias  0.13781242 0.003444638 0.006012617 0.02380853 0.015722855
#ReadPosRankSum
#Good               0.01278001
#Medium             0.01529348
#FS0                0.01407974
#Bad_StrandBias     0.02137231

#Residual Deviance: 166247.9 
#AIC: 166295.9 
exp(coef(model))
#(Intercept)        QD          FS        SOR MQRankSum
#Good           8.662480e+04 0.5567569 0.572926798  0.9668627 0.5496610
#Medium         2.264369e+00 0.5367088 1.763557921  8.7798430 0.4354467
#FS0            9.791020e+05 0.7231275 0.006406514  0.4247575 0.7585314
#Bad_StrandBias 1.671532e-08 0.9507121 2.614913988 39.7116419 0.5997341
#ReadPosRankSum
#Good                0.7766564
#Medium              0.6956091
#FS0                 0.8259530
#Bad_StrandBias      1.0811686


#####################################################################
############################ PART 4 #################################
#####################################################################

### Constructing VQSR resources

## Stratify Very_Good variants
very_good_strat1_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Very_Good" &
           GMM_K5_Very_Good >= 0.0 & GMM_K5_Very_Good <= 0.25)
very_good_strat2_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Very_Good" &
           GMM_K5_Very_Good >= 0.25 & GMM_K5_Very_Good <= 0.5)
very_good_strat3_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Very_Good" &
           GMM_K5_Very_Good >= 0.5 & GMM_K5_Very_Good <= 0.6)
very_good_strat4_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Very_Good" &
           GMM_K5_Very_Good >= 0.6 & GMM_K5_Very_Good <= 0.7)
very_good_strat5_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Very_Good" &
           GMM_K5_Very_Good >= 0.7 & GMM_K5_Very_Good <= 0.8)
very_good_strat6_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Very_Good" &
           GMM_K5_Very_Good >= 0.8 & GMM_K5_Very_Good <= 0.9)
very_good_strat7_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Very_Good" &
           GMM_K5_Very_Good >= 0.9)
## Check metrics
very_good_strat1_summary	<- very_good_strat1_prob %>%
  summarise(
    n = n(),
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(very_good_strat1_summary)						  
# A tibble: 1 × 6
#n    QD    FS   SOR MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1    10  23.8  7.60 0.339      1.69         -0.567
sum(very_good_strat1_prob$HF_Violations)
#[1] 0
very_good_strat2_summary	<- very_good_strat2_prob %>%
  summarise(
    n = n(),
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(very_good_strat2_summary)						  
# A tibble: 1 × 6
#n    QD    FS   SOR MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1   870  15.7  6.67  1.85    -0.168              0
sum(very_good_strat2_prob$HF_Violations)
#[1] 0
very_good_strat3_summary	<- very_good_strat3_prob %>%
  summarise(
    n = n(),
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(very_good_strat3_summary)		
# A tibble: 1 × 6
#n    QD    FS   SOR MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1  2264  16.4  4.99  1.27         0          0.146
sum(very_good_strat3_prob$HF_Violations)
#[1] 0
very_good_strat4_summary	<- very_good_strat4_prob %>%
  summarise(
    n = n(),
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(very_good_strat4_summary)		
# A tibble: 1 × 6
#n    QD    FS   SOR MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1  2499  17.0  4.77  1.19         0          0.102
sum(very_good_strat4_prob$HF_Violations)
#[1] 0
very_good_strat5_summary	<- very_good_strat5_prob %>%
  summarise(
    n = n(),
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(very_good_strat5_summary)		
#n    QD    FS   SOR MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1  2980  17.7  5.02  1.26         0          0.182
sum(very_good_strat5_prob$HF_Violations)
#[1] 0
very_good_strat6_summary	<- very_good_strat6_prob %>%
  summarise(
    n = n(),
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(very_good_strat6_summary)	
# A tibble: 1 × 6
#n    QD    FS   SOR MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1  4502  18.8  5.12  1.30         0          0.099
sum(very_good_strat6_prob$HF_Violations)
#[1] 0
very_good_strat7_summary	<- very_good_strat7_prob %>%
  summarise(
    n = n(),
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(very_good_strat7_summary)	
# A tibble: 1 × 6
#    QD    FS   SOR MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl>     <dbl>          <dbl>
# 1 71798  28.6  3.52 0.707         0          0.169
sum(very_good_strat7_prob$HF_Violations)
#[1] 0

## Analyse variant context annotations across the medium group
Very_Good_Strats <- bind_rows(
  very_good_strat1_prob %>% mutate(Very_Good_Prob = "0.0–0.25"),
  very_good_strat2_prob %>% mutate(Very_Good_Prob = "0.25–0.5"),
  very_good_strat3_prob %>% mutate(Very_Good_Prob = "0.5–0.6"),
  very_good_strat4_prob %>% mutate(Very_Good_Prob = "0.6–0.7"),
  very_good_strat5_prob %>% mutate(Very_Good_Prob = "0.7–0.8"),
  very_good_strat6_prob %>% mutate(Very_Good_Prob = "0.8–0.9"),
  very_good_strat7_prob %>% mutate(Very_Good_Prob = "0.9–1.0")
) %>%
  pivot_longer(c(QD,FS,SOR,MQRankSum,ReadPosRankSum),
               names_to="Metric", values_to="Value")
Very_Good_Strats$Metric <- factor(
  Very_Good_Strats$Metric,
  levels = c("QD", "FS", "SOR", "MQRankSum", "ReadPosRankSum")
)

Annotation_Metrics_Very_Good_Probs_Stratification <- ggplot(Very_Good_Strats, aes(Very_Good_Prob, Value, fill=Very_Good_Prob)) +
  geom_boxplot(outlier.size=0.3) +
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
Annotation_Metrics_Very_Good_Probs_Stratification
png("./Figures/Very_Good_Probs_Stratification_K5_Lentil_INDELs.png", width = 4000, height = 2500, res = 300)
print(Annotation_Metrics_Very_Good_Probs_Stratification)
dev.off()

## Stratify Good variants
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
## Check metrics
good_strat1_summary	<- good_strat1_prob %>%
  summarise(
    n = n(),
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(good_strat1_summary)
# A tibble: 1 × 6
#      n    QD    FS   SOR MQRankSum ReadPosRankSum
#1    11  3.43  3.83 0.821     -3.84            2.6
sum(good_strat1_prob$HF_Violations)
#[1] 5

good_strat2_summary	<- good_strat2_prob %>%
  summarise(
    n = n(),
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(good_strat2_summary)
# A tibble: 1 × 6
#      n    QD    FS   SOR MQRankSum ReadPosRankSum
#1   761  13.7  5.38  1.85    -0.217              0
sum(good_strat2_prob$HF_Violations)
#[1] 12

good_strat3_summary	<- good_strat3_prob %>%
  summarise(
    n = n(),
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(good_strat3_summary)
# A tibble: 1 × 6
#      n    QD    FS   SOR MQRankSum ReadPosRankSum
#1  3960  10.6  4.77  1.53    -0.853              0
sum(good_strat3_prob$HF_Violations)
#[1] 180

good_strat4_summary	<- good_strat4_prob %>%
  summarise(
    n = n(),
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(good_strat4_summary)
# A tibble: 1 × 6
#      n    QD    FS   SOR MQRankSum ReadPosRankSum
#1  6547  6.79  3.68  2.15     -1.38              0
sum(good_strat4_prob$HF_Violations)
#[1] 230

good_strat5_summary	<- good_strat5_prob %>%
  summarise(
    n = n(),
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(good_strat5_summary)
# A tibble: 1 × 6
#      n    QD    FS   SOR MQRankSum ReadPosRankSum
#1  8610  7.82  3.98  1.93    -0.674          0.135
sum(good_strat5_prob$HF_Violations)
#[1] 351

good_strat6_summary	<- good_strat6_prob %>%
  summarise(
    n = n(),
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(good_strat6_summary)
# A tibble: 1 × 6
#      n    QD    FS   SOR MQRankSum ReadPosRankSum
#1 10957  7.14  4.02  1.48    -0.812          0.063
sum(good_strat6_prob$HF_Violations)
#[1] 652

good_strat7_summary	<- good_strat7_prob %>%
  summarise(
    n = n(),
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(good_strat7_summary)
# A tibble: 1 × 6
#      n    QD    FS   SOR MQRankSum ReadPosRankSum
#1 59971  5.61  2.52 0.856    -0.778          0.157
sum(good_strat7_prob$HF_Violations)
#[1] 6617
good_strat7_summary	<- good_strat7_prob %>%
  summarise(
    n = n(),
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(good_strat7_summary)		
# A tibble: 1 × 6
#n    QD    FS   SOR MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#59971  5.61  2.52 0.856    -0.778          0.157

sum(good_strat7_prob$HF_Violations)
#[1]6617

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
  pivot_longer(c(QD,FS,SOR,MQRankSum,ReadPosRankSum),
               names_to="Metric", values_to="Value")
Good_Strats$Metric <- factor(
  Good_Strats$Metric,
  levels = c("QD", "FS", "SOR", "MQRankSum", "ReadPosRankSum")
)

Annotation_Metrics_Good_Probs_Stratification <- ggplot(Good_Strats, aes(Good_Prob, Value, fill=Good_Prob)) +
  geom_boxplot(outlier.size=0.3) +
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
png("./Figures/Good_Probs_Stratification_K5_Lentil_INDELs.png", width = 4000, height = 2500, res = 300)
print(Annotation_Metrics_Good_Probs_Stratification)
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
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(medium_strat1_summary)
# A tibble: 1 × 6
#n    QD    FS   SOR MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1    19  3.71  13.2  1.21     -1.80          -3.05
sum(medium_strat1_prob$HF_Violations)
#[1] 5
medium_strat2_summary	<- medium_strat2_prob %>%
  summarise(
    n = n(),
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(medium_strat2_summary)
# A tibble: 1 × 6
#n    QD    FS   SOR MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1   850  14.0  7.12  2.13    -0.319          0.172
sum(medium_strat2_prob$HF_Violations)
#[1] 10

medium_strat3_summary	<- medium_strat3_prob %>%
  summarise(
    n = n(),
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(medium_strat3_summary)
# A tibble: 1 × 6
#n    QD    FS   SOR MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1  3360  8.01  7.46  2.15    -0.967              0
sum(medium_strat3_prob$HF_Violations)
#[1] 258

medium_strat4_summary	<- medium_strat4_prob %>%
  summarise(
    n = n(),
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(medium_strat4_summary)
# A tibble: 1 × 6
#n    QD    FS   SOR MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1  3834  8.02  7.89  2.26    -0.967          0.056
sum(medium_strat4_prob$HF_Violations)
#[1] 255
medium_strat5_summary	<- medium_strat5_prob %>%
  summarise(
    n = n(),
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(medium_strat5_summary)
# A tibble: 1 × 6
#n    QD    FS   SOR MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1  4666  7.73  8.57  2.35     -1.01         0.0455
sum(medium_strat5_prob$HF_Violations)
#[1]  374
medium_strat6_summary	<- medium_strat6_prob %>%
  summarise(
    n = n(),
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(medium_strat6_summary)
# A tibble: 1 × 6
#n    QD    FS   SOR MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1  7540  7.29  10.2  2.49    -0.988           0.07
sum(medium_strat6_prob$HF_Violations)
#[1] 618
medium_strat7_summary	<- medium_strat7_prob %>%
  summarise(
    n = n(),
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(medium_strat7_summary)
# A tibble: 1 × 6
#n    QD    FS   SOR MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1 45420  5.23  11.4  2.34     -1.28              0
sum(medium_strat7_prob$HF_Violations)
#[1] 4691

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
  pivot_longer(c(QD,FS,SOR,MQRankSum,ReadPosRankSum),
               names_to="Metric", values_to="Value")
Medium_Strats$Metric <- factor(
  Medium_Strats$Metric,
  levels = c("QD", "FS", "SOR", "MQRankSum", "ReadPosRankSum")
)

Annotation_Metrics_Medium_Probs_Stratification <- ggplot(Medium_Strats, aes(Medium_Prob, Value, fill=Medium_Prob)) +
  geom_boxplot(outlier.size=0.3) +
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
png("./Figures/Medium_Probs_Stratification_K5_Lentil_INDELs.png", width = 4000, height = 2500, res = 300)
print(Annotation_Metrics_Medium_Probs_Stratification)
dev.off()
## Stratify FS0 variants   # lentil: one block per low cluster (B. napus: one 'Bad' block)
fs0_strat1_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "FS0" &
           GMM_K5_FS0 >= 0.0 & GMM_K5_FS0 <= 0.25)
fs0_strat2_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "FS0" &
           GMM_K5_FS0 >= 0.25 & GMM_K5_FS0 <= 0.5)
fs0_strat3_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "FS0" &
           GMM_K5_FS0 >= 0.5 & GMM_K5_FS0 <= 0.6)
fs0_strat4_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "FS0" &
           GMM_K5_FS0 >= 0.6 & GMM_K5_FS0 <= 0.7)
fs0_strat5_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "FS0" &
           GMM_K5_FS0 >= 0.7 & GMM_K5_FS0 <= 0.8)
fs0_strat6_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "FS0" &
           GMM_K5_FS0 >= 0.8 & GMM_K5_FS0 <= 0.9)
fs0_strat7_prob <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "FS0" &
           GMM_K5_FS0 >= 0.9)

## Check metrics
fs0_strat1_summary	<- fs0_strat1_prob %>%
  summarise(
    n = n(),
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(fs0_strat1_summary)
# A tibble: 1 × 6
#n    QD    FS   SOR MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1    28  17.9  382.  6.28     -0.09          0.184
sum(fs0_strat1_prob$HF_Violations)
#[1] 20

fs0_strat7_summary	<- fs0_strat7_prob %>%
  summarise(
    n = n(),
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )						
print(fs0_strat7_summary)
# A tibble: 1 × 6
#n    QD    FS   SOR MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1 174372  13.7     0 0.693         0          0.114
sum(fs0_strat7_prob$HF_Violations)
#[1] 4105

## Analyse variant context annotations across the medium group
FS0_Strats <- bind_rows(
  fs0_strat1_prob %>% mutate(FS0_Prob = "0.0–0.25"),
  fs0_strat2_prob %>% mutate(FS0_Prob = "0.25–0.5"),
  fs0_strat3_prob %>% mutate(FS0_Prob = "0.5–0.6"),
  fs0_strat4_prob %>% mutate(FS0_Prob = "0.6–0.7"),
  fs0_strat5_prob %>% mutate(FS0_Prob = "0.7–0.8"),
  fs0_strat6_prob %>% mutate(FS0_Prob = "0.8–0.9"),
  fs0_strat7_prob %>% mutate(FS0_Prob = "0.9–1.0")
) %>%
  pivot_longer(c(QD,FS,SOR,MQRankSum,ReadPosRankSum),
               names_to="Metric", values_to="Value")
FS0_Strats$Metric <- factor(
  FS0_Strats$Metric,
  levels = c("QD", "FS", "SOR", "MQRankSum", "ReadPosRankSum")
)

Annotation_Metrics_FS0_Probs_Stratification <- ggplot(FS0_Strats, aes(FS0_Prob, Value, fill=FS0_Prob)) +
  geom_boxplot(outlier.size=0.3) +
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
Annotation_Metrics_FS0_Probs_Stratification
png("./Figures/FS0_Probs_Stratification_K5_Lentil_INDELs.png", width = 4000, height = 2500, res = 300)
print(Annotation_Metrics_FS0_Probs_Stratification)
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
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )
print(badsb_strat1_summary)
# A tibble: 1 × 6
#n    QD    FS   SOR MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl>     <dbl>          <dbl>
 # 1   403  14.6  203.  7.52    -0.764              0
sum(badsb_strat1_prob$HF_Violations)
#[1] 233

badsb_strat7_summary	<- badsb_strat7_prob %>%
  summarise(
    n = n(),
    across(c(QD, FS, SOR, MQRankSum, ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )						
print(badsb_strat7_summary)
# A tibble: 1 × 6
#n    QD    FS   SOR MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1 29643  14.2  36.5  4.06    -0.889              0
sum(badsb_strat7_prob$HF_Violations)
#[1] 1253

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
  pivot_longer(c(QD,FS,SOR,MQRankSum,ReadPosRankSum),
               names_to="Metric", values_to="Value")
BadSB_Strats$Metric <- factor(
  BadSB_Strats$Metric,
  levels = c("QD", "FS", "SOR", "MQRankSum", "ReadPosRankSum")
)

Annotation_Metrics_BadSB_Probs_Stratification <- ggplot(BadSB_Strats, aes(BadSB_Prob, Value, fill=BadSB_Prob)) +
  geom_boxplot(outlier.size=0.3) +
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
png("./Figures/BadSB_Probs_Stratification_K5_Lentil_INDELs.png", width = 4000, height = 2500, res = 300)
print(Annotation_Metrics_BadSB_Probs_Stratification)
dev.off()
### Prepare the training data set

## Filter very good variants
VQSR_training_very_good <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Very_Good" & GMM_K5_Very_Good >= 0.7)

## Filter good variants
VQSR_training_good <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Good" & GMM_K5_Good >= 0.7)

## Filter medium variants
VQSR_training_medium <- Clustering_Subset_Complete %>%
  filter(GMM_K5 == "Medium" & GMM_K5_Med >= 0.7)

## Summary: very good
VQSR_training_very_good_summary	<- VQSR_training_very_good %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQRankSum,ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )						
print(VQSR_training_very_good_summary)
# A tibble: 1 × 6
#n    QD    FS   SOR MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1 79280  28.2  3.68 0.745         0          0.162

## Summary: good
VQSR_training_good_summary	<- VQSR_training_good %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQRankSum,ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )						
print(VQSR_training_good_summary)
# A tibble: 1 × 6
#n    QD    FS   SOR MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1 79538  5.91  2.86 0.944    -0.770          0.141

## Summary: medium
VQSR_training_medium_summary	<- VQSR_training_medium %>%
  summarise(
    n = n(),
    across(c(QD,FS,SOR,MQRankSum,ReadPosRankSum),
           \(x) median(x, na.rm = TRUE))
  )						
print(VQSR_training_medium_summary)
# A tibble: 1 × 6
#n    QD    FS   SOR MQRankSum ReadPosRankSum
#<int> <dbl> <dbl> <dbl>     <dbl>          <dbl>
#  1 57626  5.53  11.2  2.37     -1.24              0

# Create a simple table for GATK to select good variants
VQSR_training_variants_very_good <- VQSR_training_very_good %>%
  select(VariantID)

# create BED file for good
VQSR_training_very_good_coords <- VQSR_training_variants_very_good %>%
  separate(VariantID, into=c("chr","pos"), sep="_") %>%
  select(chr,pos) %>%
  arrange(chr, as.numeric(pos))

# Save as BED
write.table(VQSR_training_very_good_coords, "./TRAINING/VQSR_training_INDEL_very_good_Lentil.txt",
            sep="\t", row.names=FALSE, col.names=FALSE, quote=FALSE)

# Create a simple table for GATK to select good variants
VQSR_training_variants_good <- VQSR_training_good %>%
  select(VariantID)

# create BED file for good
VQSR_training_good_coords <- VQSR_training_variants_good %>%
  separate(VariantID, into=c("chr","pos"), sep="_") %>%
  select(chr,pos) %>%
  arrange(chr, as.numeric(pos))

# Save as BED
write.table(VQSR_training_good_coords, "./TRAINING/VQSR_training_INDEL_good_Lentil.txt",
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
write.table(VQSR_training_medium_coords, "./TRAINING/VQSR_training_INDEL_medium_Lentil.txt",
            sep="\t", row.names=FALSE, col.names=FALSE, quote=FALSE)


## Record R and package versions used in this script (lentil)
writeLines(capture.output(sessionInfo()), "sessionInfo_Clustering_Round1_Lentil_INDELs.txt")
pkgs <- c("VariantAnnotation", "dplyr", "ggplot2", "cluster", "factoextra", "tibble", "ClusterR",
          "tidyr", "ComplexHeatmap", "RColorBrewer", "purrr", "scales", "ggrepel", "mclust",
          "circlize", "paletteer", "nnet", "ggalluvial", "viridisLite", "cowplot")
#package version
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


pkg_versions <- data.frame(package = pkgs,
                           version = sapply(pkgs, function(p) as.character(packageVersion(p))),
                           row.names = NULL)
pkg_versions <- rbind(data.frame(package = "R", version = paste(R.version$major, R.version$minor, sep = ".")),
                      pkg_versions)
print(pkg_versions)
write.table(pkg_versions, "package_versions_Clustering_Round1_Lentil_INDELs.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)

save.image("lentil_indels_session_final.RData")
