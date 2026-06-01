# Load expression and metadata files
library(readxl)       
library(readr)       
library(tidyverse)    
library(edgeR)        
library(ggplot2)
library(ggbiplot)     
library(pheatmap)     
library(corrplot)     
library(vcd)          
library(variancePartition)
library(BiocParallel) 

base_dir = "path_to_input"

#Load and clean metadata 
FINAL_METADATA_COMPLETE_for_analysis = read_excel(paste0(base_dir, "FINAL_METADATA_COMPLETE_for_analysis.xlsx")) %>%
  as.data.frame() %>%
  tibble::column_to_rownames("Run") %>%
  mutate(
    tissue = as.factor(tissue),
    `Age at Death` = as.numeric(ifelse(`Age at Death` == "90 or Older", 90, `Age at Death`))
  )

#Load filtered count matrix
Raw_CountMatrix_AllData = read_excel(paste0(base_dir, "Raw_CountMatrix_AllData_GeneNames.xlsx")) %>%
  as.data.frame() %>%
  tibble::column_to_rownames("Genes") %>%
  dplyr::select(any_of(rownames(FINAL_METADATA_COMPLETE_for_analysis))) 

#Subset main tissues of interest
tejidos_interes = c("Spinal Cord Cervical", "Cerebellum", "Cortex Motor Lateral", 
                    "Cortex Motor Medial", "Spinal Cord Lumbar", "Cortex Frontal")

FINAL_METADATA_COMPLETE_for_analysis_ALS_Tissues = FINAL_METADATA_COMPLETE_for_analysis %>%
  filter(tissue %in% tejidos_interes)

Raw_CountMatrix_ALS_Tissues = Raw_CountMatrix_AllData %>%
  dplyr::select(any_of(rownames(FINAL_METADATA_COMPLETE_for_analysis_ALS_Tissues)))


# Visualizing covariates via PCA
#Data alignment and validation
Raw_CountMatrix_ALS_Tissues = Raw_CountMatrix_ALS_Tissues[, rownames(FINAL_METADATA_COMPLETE_for_analysis_ALS_Tissues)]
stopifnot(all(rownames(FINAL_METADATA_COMPLETE_for_analysis_ALS_Tissues) == colnames(Raw_CountMatrix_ALS_Tissues)))

#DGE object and filtering
dge_ALS_Tissues = DGEList(counts = Raw_CountMatrix_ALS_Tissues, samples = FINAL_METADATA_COMPLETE_for_analysis_ALS_Tissues)

#Filter low expressed genes
keep = filterByExpr(dge_ALS_Tissues, model.matrix(~ 0 + tissue, data = FINAL_METADATA_COMPLETE_for_analysis_ALS_Tissues))
dge_ALS_Tissues = dge_ALS_Tissues[keep, , keep.lib.sizes=F]

#Normalization
dge_ALS_Tissues = calcNormFactors(dge_ALS_Tissues, method = "TMM")  

#PCA
pca_analysis_ALS_Tissues = prcomp(t(edgeR::cpm(dge_ALS_Tissues, log=TRUE)))

#Calculate variance percentage for axis labels
pc_var = pca_analysis_ALS_Tissues$sdev^2
pc_perc = round(100 * pc_var / sum(pc_var), 1)
label_pc1 = paste0("PC1 (", pc_perc[1], "%)")
label_pc2 = paste0("PC2 (", pc_perc[2], "%)")


#Plotting helper function 
generate_custom_pca = function(pca_obj, metadata, group_var, palette, file_suffix) {
  
  p = ggbiplot::ggbiplot(pca_obj, 
                         var.axes = FALSE, 
                         groups = metadata[[group_var]], 
                         point.size = 4,
                         ellipse = FALSE,        
                         alpha = 0.7) + 
    labs(
      subtitle = paste("Grouped by", group_var),
      x = label_pc1,
      y = label_pc2,
      color = group_var
    ) + 
    scale_color_manual(values = palette) +
    theme_classic() + 
    theme(
      aspect.ratio = 1,              
      legend.position = "bottom",    
      legend.box = "horizontal",   
      plot.title = element_text(size = 28, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 18, hjust = 0.5, margin = ggplot2::margin(b = 15)),
      axis.title = element_text(size = 22, face = "bold"),
      axis.text = element_text(size = 18, color = "black"),
      legend.title = element_text(size = 12, face = "bold"),
      legend.text = element_text(size = 10),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 1.2)
    )
  return(p) 
}

#Generate plots

# 1. PCA by Library Preparation Method
plot_lib = generate_custom_pca(pca_obj = pca_analysis_ALS_Tissues, 
                               metadata = FINAL_METADATA_COMPLETE_for_analysis_ALS_Tissues, 
                               group_var = "library_preparation_method", 
                               palette = c("#E64B35", "#4DBBD5"), 
                               file_suffix = "LibMethod")

# 2. PCA by Condition
plot_cond = generate_custom_pca(pca_obj = pca_analysis_ALS_Tissues, 
                                metadata = FINAL_METADATA_COMPLETE_for_analysis_ALS_Tissues, 
                                group_var = "Condition", 
                                palette = c("#00468B", "#ED0000"), 
                                file_suffix = "Condition")

# 3. PCA by Tissue
plot_tissue = generate_custom_pca(pca_obj = pca_analysis_ALS_Tissues, 
                                  metadata = FINAL_METADATA_COMPLETE_for_analysis_ALS_Tissues, 
                                  group_var = "tissue", 
                                  palette = c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B4"), 
                                  file_suffix = "Tissue")
# 4. PCA by Sex
plot_sex = generate_custom_pca(pca_obj = pca_analysis_ALS_Tissues, 
                               metadata = FINAL_METADATA_COMPLETE_for_analysis_ALS_Tissues, 
                               group_var = "Sex", 
                               palette = c("#E69F00", "#56B4E9"), 
                               file_suffix = "Sex")

# 5. PCA by Motor Onset
plot_motor = generate_custom_pca(pca_obj = pca_analysis_ALS_Tissues, 
                                 metadata = FINAL_METADATA_COMPLETE_for_analysis_ALS_Tissues, 
                                 group_var = "MotorOnset", 
                                 palette = c("#005F73", "#0A9396", "#94D2BD", "#E9D8A6", "#EE9B00"), 
                                 file_suffix = "MotorOnset")

plot_lib
plot_cond
plot_tissue
plot_sex
plot_motor


# Tissue-specific covariate visualization using PCA

#Define target tissues
target_tissues = c("Spinal Cord Cervical", "Spinal Cord Lumbar", "Cerebellum")

#Loop through each tissue 
for (t in target_tissues) {
  
  # 1. Subset data for the specific tissue
  meta_sub = FINAL_METADATA_COMPLETE_for_analysis_ALS_Tissues[
    FINAL_METADATA_COMPLETE_for_analysis_ALS_Tissues$tissue == t, 
  ]
  counts_sub = Raw_CountMatrix_ALS_Tissues[, rownames(meta_sub)]
  
  # 2. Create DGE object and process
  dge = DGEList(counts = counts_sub, samples = meta_sub)
  
  #Filter low expressed genes 
  keep = filterByExpr(dge, model.matrix(~ 0 + tissue, data = meta_sub))
  dge = dge[keep, , keep.lib.sizes = FALSE]
  
  #Normalization
  dge = calcNormFactors(dge, method = "TMM")
  
  # 3. PCA Analysis
  pca_res = prcomp(t(edgeR::cpm(dge, log = TRUE)))
  
  #Calculate variance for axis labels
  pc_perc = round(100 * pca_res$sdev^2 / sum(pca_res$sdev^2), 1)
  
  # 4. Generate and print the plot
  p = ggbiplot::ggbiplot(pca_res, var.axes = FALSE, 
                         groups = meta_sub$library_preparation_method, 
                         point.size = 4, alpha = 0.7) +
    labs(title = paste("Tissue:", toupper(t)),
         subtitle = "Grouped by Library Preparation Method",
         x = paste0("PC1 (", pc_perc[1], "%)"), 
         y = paste0("PC2 (", pc_perc[2], "%)"),
         color = "Library Method") +
    scale_color_manual(values = c("#E64B35", "#4DBBD5")) +
    theme_classic() +
    theme(aspect.ratio = 1, 
          legend.position = "bottom",
          plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
          axis.title = element_text(size = 12, face = "bold"),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 1))
  
  print(p)
}

# Collinearity evaluation

#Categorical Variables: Cramér's V association 

#Filter and format only complete categorical variables 
categoricas = FINAL_METADATA_COMPLETE_for_analysis_ALS_Tissues %>% 
  dplyr::select(-Bases, -`Age at Death`, -MotorOnset) %>%
  mutate(across(everything(), as.factor)) %>%
  mutate(tissue = droplevels(tissue)) %>%
  as.data.frame()

#Initialize an empty matrix to store Cramér's V values
n = ncol(categoricas)
matriz_cramer = matrix(NA, nrow = n, ncol = n, dimnames = list(colnames(categoricas), colnames(categoricas)))

#Calculate Cramér's V for all variable pairs
for (i in seq_len(n)) {
  for (j in i:n) {
    tabla = table(na.omit(categoricas[, c(i, j)]))
    
    if (nrow(tabla) > 1 && ncol(tabla) > 1) {
      cv = vcd::assocstats(tabla)$cramer
      matriz_cramer[i, j] = cv
      matriz_cramer[j, i] = cv
    } else {
      matriz_cramer[i, j] = 0
      matriz_cramer[j, i] = 0
    }
  }
}

#Plot Cramér's V Heatmap
colores_cramer = colorRampPalette(c("#F7F7F7", "#D6604D", "#B2182B"))(200)

corrplot::corrplot(matriz_cramer,
                   method = "color",           
                   type = "upper",             
                   addCoef.col = "black",      
                   tl.col = "black",           
                   tl.srt = 45,                
                   tl.cex = 0.8,               
                   number.cex = 0.8,           
                   col = colores_cramer,
                   is.corr = FALSE,            
                   cl.pos = "r",               
                   cl.ratio = 0.2,             
                   diag = FALSE,               
                   mar = c(0, 0, 3, 0),        
                   title = "Categorical variables association (Cramér's V)")

#Numerical Variables: Spearman correlation 

#Select numeric columns 
num = FINAL_METADATA_COMPLETE_for_analysis_ALS_Tissues %>% 
  dplyr::select(`Age at Death`, Bases) %>%
  select_if(is.numeric)

if (ncol(num) >= 2) {
  #Calculate Spearman correlation
  cor_matrix = cor(num, use = "pairwise.complete.obs", method = "spearman")
  
  colores_spearman = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(200)
  
  corrplot::corrplot(cor_matrix,
                     method = "color",
                     type = "upper",
                     addCoef.col = "black",
                     tl.col = "black",
                     tl.srt = 45,
                     tl.cex = 0.8,
                     number.cex = 0.8,
                     col = colores_spearman,
                     diag = FALSE,             
                     mar = c(0, 0, 3, 0),
                     title = "Numerical variables correlation (Spearman)")
}


# Variance evaluation

#Variance explained (R2) across PCs

pcs_to_use = paste0("PC", 1:min(10, ncol(pca_analysis_ALS_Tissues$x)))
pc_scores = as.data.frame(pca_analysis_ALS_Tissues$x[, pcs_to_use, drop = FALSE])

#R² Calculation 
covs = c("Condition", "Sex", "Age at Death", "library_preparation_method", "Bases")

#R² function 
get_r2 = function(y, x) {
  ok = complete.cases(y, x)
  if (sum(ok) < 10) return(NA_real_)
  
  # Fit linear model depending on variable type
  fit = if (is.numeric(x)) lm(y[ok] ~ x[ok]) else lm(y[ok] ~ as.factor(x[ok]))
  return(summary(fit)$r.squared)
}

#Apply function over covariates and PCs
r2_mat = sapply(covs, function(v) {
  x = FINAL_METADATA_COMPLETE_for_analysis_ALS_Tissues[[v]]
  sapply(pcs_to_use, function(pcname) get_r2(pc_scores[[pcname]], x))
})
rownames(r2_mat) = pcs_to_use

#Visualization with pheatmap 
cols = colorRampPalette(c("#F7F7F7", "#F4A582", "#CA0020"))(100)
bk = seq(0, 1, length.out = length(cols) + 1)

pheatmap::pheatmap(
  mat = t(r2_mat),                            
  cluster_rows = FALSE, 
  cluster_cols = FALSE,
  color = cols,
  breaks = bk,
  display_numbers = TRUE, 
  number_format = "%.2f",
  fontsize_number = 10,                       
  na_col = "#E0E0E0",                         
  border_color = "white",                     
  legend_breaks = seq(0, 1, by = 0.25),
  legend_labels = sprintf("%.2f", seq(0, 1, by = 0.25)),
  main = "Variance Explained (R²) across PCs",
  angle_col = "45",                           
  fontsize = 12                               
)


### Variance partitioning

#Scale continuous variables 
FINAL_METADATA_COMPLETE_for_analysis_ALS_Tissues$Age_scaled = scale(FINAL_METADATA_COMPLETE_for_analysis_ALS_Tissues$`Age at Death`)
FINAL_METADATA_COMPLETE_for_analysis_ALS_Tissues$Bases_scaled = scale(FINAL_METADATA_COMPLETE_for_analysis_ALS_Tissues$Bases)

#Compute log2 CPM expression matrix
expr_vpart = edgeR::cpm(dge_ALS_Tissues, log = TRUE)

#Define Model 
form = ~ (1 | library_preparation_method) + (1 | Condition) + (1 | Sex) + Age_scaled + Bases_scaled


#Fit Model (Parallel Processing)
param = BiocParallel::SnowParam(10, "SOCK", progressbar = TRUE)

varPart = variancePartition::fitExtractVarPartModel(expr_vpart, 
                                                    form, 
                                                    FINAL_METADATA_COMPLETE_for_analysis_ALS_Tissues, 
                                                    BPPARAM = param)

#Sort variables by total variance explained
vp = variancePartition::sortCols(varPart)

#Plot 1: Bar plot for Top 20 Genes
plot_vp_bars = variancePartition::plotPercentBars(vp[1:20, ]) +
  labs(
    title = "Variance Partitioning: Top 20 Genes",
    subtitle = "Percentage of variance explained by each covariate"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5, margin = ggplot2::margin(b = 10)),
    axis.text = element_text(size = 10, color = "black"),
    legend.position = "right"
  )

#Plot 2: Violin plot across ALL genes
plot_vp_violins = variancePartition::plotVarPart(vp) +
  labs(
    title = "Global Variance Partitioning",
    subtitle = "Distribution of variance explained across all genes"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5, margin = ggplot2::margin(b = 10)),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    legend.position = "none" 
  )

plot_vp_bars
plot_vp_violins

