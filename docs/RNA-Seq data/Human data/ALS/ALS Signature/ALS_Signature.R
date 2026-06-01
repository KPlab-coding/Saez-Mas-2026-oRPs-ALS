# Load DE results from U2OS cells expressing ALS-associated mutations
library(rmarkdown)
library(readxl)
library(dplyr)
library(tibble)
library(edgeR)
library(limma)
library(Boruta)
library(ggplot2)
library(ggpubr)
library(patchwork)
library(GSVA)      
library(openxlsx)
library(survival)
library(survminer)
library(readr)
library(stringr)
library(pROC)

#Load directories
main_dir = "path_to_input"
base_dir = "path_to_input"
blood_dir = "path_to_input"
val_dir = "path_to_input"
hnRNPA2_dir = "path_to_input"
TDP43_dir = "path_to_input"
PR97_dir = "path_to_input"

#Load datasets
DE_hnRNPA2 = as.data.frame(read_excel(paste0(hnRNPA2_dir,"hnRPA2_DOX_vs_CT_DE_Sept2025.xlsx")))
DE_TDP43 = as.data.frame(read_excel(paste0(TDP43_dir,"DE_TDP43.xlsx")))
DE_PR97 = as.data.frame(read_excel(paste0(PR97_dir,"DE_PR97.xlsx")))

#Filter them
# 1. hnRNPA2
hnRPA2_UP_filtered = DE_hnRNPA2 %>%
  filter(PValue < 0.01 & logFC > 0.5)
hnRPA2_UP_filtered_genes = hnRPA2_UP_filtered$hgnc_symbol

# 2. TDP43
DE_TDP43_UP_filtered = DE_TDP43 %>%
  filter(PValue < 0.01 & logFC > 0.5)
DE_TDP43_UP_filtered_genes = DE_TDP43_UP_filtered$hgnc_symbol

# 3. PR97
DE_PR97_UP_filtered = DE_PR97 %>%
  filter(PValue < 0.01 & logFC > 0.5)
DE_PR97_UP_filtered_genes = DE_PR97_UP_filtered$hgnc_symbol

#Take the overlapping genes
Shared_Genes = intersect(intersect(hnRPA2_UP_filtered_genes, DE_TDP43_UP_filtered_genes), 
                         DE_PR97_UP_filtered_genes)

cat("Genes commonly upregulated across the three ALS-mutant cell lines:",length(Shared_Genes))



# Refinement of the signature using machine learning

#==============================================
# Load cervical spinal cord data from NYGC 
#==============================================

# 1. Load and synchronize data
meta_spinalcord_cervical = read_excel(paste0(base_dir, "FINAL_METADATA_COMPLETE.xlsx")) %>%
  as.data.frame() %>%
  filter(tissue == "Spinal Cord Cervical") %>%
  mutate(
    Age = as.numeric(ifelse(`Age at Death` == "90 or Older", 90, `Age at Death`)),
    Age_scaled = as.numeric(scale(Age)),
    Age2_scaled = as.numeric(scale(Age^2)),
    Run_temp = Run 
  ) %>%
  column_to_rownames("Run_temp")

counts_spinalcord_cervical = read_excel(paste0(base_dir, "Raw_CountMatrix_AllData_GeneNames.xlsx")) %>%
  as.data.frame() %>%
  column_to_rownames("Genes") %>%
  dplyr::select(all_of(rownames(meta_spinalcord_cervical))) 

# 2. Filtering and normalization 
dge_sc_Cervical = DGEList(counts = counts_spinalcord_cervical, samples = meta_spinalcord_cervical)
dge_sc_Cervical = dge_sc_Cervical[filterByExpr(dge_sc_Cervical), , keep.lib.sizes = FALSE]
dge_sc_Cervical = calcNormFactors(dge_sc_Cervical, method = "TMM")

# 3. Batch effect removal based on covariable analysis
logcounts_sc_Cervical = removeBatchEffect(
  x = edgeR::cpm(dge_sc_Cervical, log = TRUE),
  batch = as.factor(meta_spinalcord_cervical$library_preparation_method),
  covariates = model.matrix(~ Age_scaled + Age2_scaled + Sex, data = meta_spinalcord_cervical)[, -1],
  design = model.matrix(~ Condition, data = meta_spinalcord_cervical)
)


#==============================================
# Machine learning selection
#==============================================

# Transpose to have samples as rows and genes as columns
ml_data = as.data.frame(t(logcounts_sc_Cervical))
ml_data$Condition = as.factor(meta_spinalcord_cervical$Condition)

# Filter for shared genes and target variable
ml_data = ml_data[, colnames(ml_data) %in% c(Shared_Genes, "Condition")]

# Feature selection using Boruta with downsampling to handle class imbalance
set.seed(1996)
n_ctrl = sum(ml_data$Condition == "Control")

boruta_output = Boruta(
  Condition ~ ., 
  data = ml_data, 
  doTrace = 2, 
  maxRuns = 500, 
  ntree = 1000,
  # Internal Random Forest balancing:
  sampsize = c(ALS = n_ctrl, Control = n_ctrl), 
  strata = ml_data$Condition
)

# Results
#print(boruta_output)
final_features = getSelectedAttributes(boruta_output, withTentative = FALSE)
ALS_Complete_Signature = Shared_Genes
ALS_refined_signature = final_features

cat(
  "Genes refined after machine learning method (count):", length(final_features), "\n",
  "Genes refined after machine learning method (names):\n", paste(final_features, collapse = ", "), "\n"
)


### Visual assessment of the signature in the training set

#Take the ALS signatures from Jensen and KEGG, for further comparisons
ALS_Jensen = c("CHMP2B","FUS","SPG11","FIG4","PFN1","TARDBP","SETX","TUBA4A","PRPH","SOD1","UBQLN2","ALS2","SMN1","SIGMAR1","NEFH",
               "TMEM106B","CCNF","TBK1","ATXN2","ANG","CHCHD10","HNRNPA1","CYLD","ERBB4","ANXA11","TIA1","VCP","MATR3-2","DAO",
               "KIF5A","DCTN1","UBQLN4","FGGY","ELP3","TRPM7","OPTN","LRP12","MATR3")

ALS_KEGG = c("TOMM40","CHP1","MAPK14","DAXX","GPX1","GRIA1","GRIA2","GRIN1","GRIN2A","GRIN2B","GRIN2C","GRIN2D","APAF1","MAP3K5",
             "NEFM","NEFH","NEFL","NOS1","CYCS","PPP3CA","PPP3CB","PPP3CC","PPP3R1","PPP3R2","MAPK11","MAPK13","MAP2K3","MAP2K6",
             "PRPH","BAD","ALS2","BAX","RAB5A","RAC1","BCL2","PRPH2","BCL2L1","MAPK12","BID","CHP2","SLC1A2","SOD1","TNF","TNFRSF1A",
             "TNFRSF1B","TP53","DERL1","CASP1","CASP3","TOMM40L","CASP9","CAT","CCS")

#Make the gene sets 
gene_set = list(
  Potential_ALS_Signature = Shared_Genes,
  Potential_ALS_Signature_RF = ALS_refined_signature,
  ALS_Jensen = ALS_Jensen,
  ALS_KEGG =ALS_KEGG )

#ssGSEA GSVA approach
gsvaPar_sc_Cervical = ssgseaParam(as.matrix(logcounts_sc_Cervical), gene_set)
gsva_sc_Cervical = gsva(gsvaPar_sc_Cervical, verbose=FALSE)

gsva_results_sc_Cervical = as.data.frame(t(as.data.frame(gsva_sc_Cervical)))
gsva_results_sc_Cervical$Run = rownames(gsva_results_sc_Cervical)

meta_spinalcord_cervical = merge(meta_spinalcord_cervical, gsva_results_sc_Cervical, by= "Run")

meta_spinalcord_cervical$Condition = factor(
  meta_spinalcord_cervical$Condition, 
  levels = c("Control", "ALS") 
)

#Colors for Control and ALS conditions
resp_colors = c("Control" = "#72A3DC", "ALS" = "#FF9742")

# ==============================================================================
# PLOT 1: Potential ALS signature (COMPLETE)
# ==============================================================================
y_max_1 = max(meta_spinalcord_cervical$Potential_ALS_Signature, na.rm = TRUE)

p1 = ggplot(meta_spinalcord_cervical, aes(x = Condition, y = Potential_ALS_Signature, fill = Condition)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
  geom_jitter(width = 0.15, size = 2.5, alpha = 0.8, shape = 21, color = "black") +
  scale_fill_manual(values = resp_colors) +
  
  stat_compare_means(method = "t.test", 
                     label = "p.format", 
                     label.x = 1.45, 
                     label.y = y_max_1 * 1.05, 
                     size = 6,          
                     fontface = "bold") + 
  
  labs(title = "Original ALS Signature",
       x = NULL, 
       y = "ssGSEA Score") +
  theme_classic() +
  theme(
    legend.position = "none",
    axis.text = element_text(size = 14, face = "bold", color = "black"), 
    axis.title = element_text(size = 15, face = "bold"),
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold")
  )

# ==============================================================================
# PLOT 2: Potential ALS signature (REFINED)
# ==============================================================================
y_max_2 = max(meta_spinalcord_cervical$Potential_ALS_Signature_RF, na.rm = TRUE)

p2 = ggplot(meta_spinalcord_cervical, aes(x = Condition, y = Potential_ALS_Signature_RF, fill = Condition)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
  geom_jitter(width = 0.15, size = 2.5, alpha = 0.8, shape = 21, color = "black") +
  scale_fill_manual(values = resp_colors) +
  
  stat_compare_means(method = "t.test", 
                     label = "p.format", 
                     label.x = 1.45, 
                     label.y = y_max_2 * 1.05, 
                     size = 6,          
                     fontface = "bold") + 
  
  labs(title = "Refined ALS Signature (RF)",
       x = NULL, 
       y = "ssGSEA Score") +
  theme_classic() +
  theme(
    legend.position = "none",
    axis.text = element_text(size = 14, face = "bold", color = "black"), 
    axis.title = element_text(size = 15, face = "bold"),
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold")
  )


final_plot = p1 + p2
print(final_plot)


# Signature validation on other ALS-affected tissues

# ==============================================================================
# VALIDATION IN OTHER TISSUES
# ==============================================================================

# 1.Load metadata and counts from NYGC 
meta_all = read_excel(paste0(base_dir, "FINAL_METADATA_COMPLETE_for_analysis.xlsx")) %>%
  as.data.frame() %>%
  mutate(
    Age = as.numeric(ifelse(`Age at Death` == "90 or Older", 90, `Age at Death`))
  )

counts_all = read_excel(paste0(base_dir, "Raw_CountMatrix_AllData_GeneNames.xlsx")) %>%
  as.data.frame() %>%
  column_to_rownames("Genes")

# 2.Define tissues 
validation_tissues = c("Spinal Cord Lumbar", "Cerebellum", "Cortex Frontal", 
                       "Cortex Motor Lateral", "Cortex Motor Medial")

# 3.GSVA function
process_validation_tissue = function(target_tissue) {
  
  #Prepare metadata
  meta_tissue = meta_all %>%
    filter(tissue == target_tissue) %>%
    mutate(
      Age_scaled = as.numeric(scale(Age)),
      Age2_scaled = as.numeric(scale(Age^2)),
      Run_temp = Run 
    ) %>%
    column_to_rownames("Run_temp")
  
  #Filtering
  counts_tissue = counts_all %>% dplyr::select(all_of(rownames(meta_tissue)))
  
  #Normalization
  dge_tissue = DGEList(counts = counts_tissue, samples = meta_tissue)
  dge_tissue = dge_tissue[filterByExpr(dge_tissue), , keep.lib.sizes = FALSE]
  dge_tissue = calcNormFactors(dge_tissue, method = "TMM")
  
  #Batch effect correction
  logcounts_tissue = removeBatchEffect(
    x = edgeR::cpm(dge_tissue, log = TRUE),
    batch = as.factor(meta_tissue$library_preparation_method),
    covariates = model.matrix(~ Age_scaled + Age2_scaled + Sex, data = meta_tissue)[, -1],
    design = model.matrix(~ Condition, data = meta_tissue)
  )
  
  #GSVA 
  gsvaPar_tissue = ssgseaParam(as.matrix(logcounts_tissue), gene_set)
  gsva_tissue = gsva(gsvaPar_tissue, verbose = FALSE)
  
  gsva_results_tissue = as.data.frame(t(as.data.frame(gsva_tissue)))
  gsva_results_tissue$Run = rownames(gsva_results_tissue)
  
  #Merging and cleaning
  meta_final = merge(meta_tissue, gsva_results_tissue, by = "Run")
  meta_final$Condition = factor(meta_final$Condition, levels = c("Control", "ALS"))
  meta_final$Tissue_Name = target_tissue
  
  return(meta_final)
}

# 4.Run the function
results_validation = lapply(validation_tissues, process_validation_tissue)
names(results_validation) = validation_tissues

#Plots
create_fancy_plot = function(data, y_var, title) {
  y_max = max(data[[y_var]], na.rm = TRUE)
  
  p = ggplot(data, aes(x = Condition, y = .data[[y_var]], fill = Condition)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
    geom_jitter(width = 0.15, size = 2.5, alpha = 0.8, shape = 21, color = "black") +
    scale_fill_manual(values = c("Control" = "#72A3DC", "ALS" = "#FF9742")) +
    
    stat_compare_means(method = "t.test", 
                       label = "p.format", 
                       label.x = 1.45, 
                       label.y = y_max * 1.05, 
                       size = 3, 
                       fontface = "bold") + 
    
    labs(title = title, x = NULL, y = "ssGSEA Score") +
    theme_classic() +
    theme(
      legend.position = "none",
      axis.text = element_text(size = 10, face = "bold", color = "black"), 
      axis.title = element_text(size = 11, face = "bold"),
      plot.title = element_text(hjust = 0.5, size = 12, face = "bold")
    )
  
  return(p)
}

#Complete signature
plots_original = lapply(results_validation, function(df) {
  create_fancy_plot(df, "Potential_ALS_Signature", df$Tissue_Name[1])
})

#Refined signature
plots_rf = lapply(results_validation, function(df) {
  create_fancy_plot(df, "Potential_ALS_Signature_RF", df$Tissue_Name[1])
})

# PLOT 1
final_plot_validation_original = wrap_plots(plots_original, ncol = 2) + 
  plot_annotation(title = 'Original ALS Signature',
                  theme = theme(plot.title = element_text(size = 15, face = "bold", hjust = 0.5)))
print(final_plot_validation_original)

# PLOT 2
final_plot_validation_rf = wrap_plots(plots_rf, ncol = 2) + 
  plot_annotation(title = 'Refined ALS Signature',
                  theme = theme(plot.title = element_text(size = 15, face = "bold", hjust = 0.5)))
print(final_plot_validation_rf)


### Validation via AUC-ROC analysis

# 1.Merge previously processed data into a single list
all_processed_data = results_validation
all_processed_data[["Spinal Cord Cervical"]] = meta_spinalcord_cervical

#Define exact order as specified in the color vector
tissue_order = c(
  "Spinal Cord Cervical", 
  "Spinal Cord Lumbar", 
  "Cerebellum", 
  "Cortex Frontal", 
  "Cortex Motor Lateral", 
  "Cortex Motor Medial"
)

all_processed_data = all_processed_data[tissue_order]

roc_results = list()

# 2.Iterate over data to calculate ROC curves
for (t_name in names(all_processed_data)) {
  df = all_processed_data[[t_name]]
  
  df$Condition = factor(df$Condition, levels = c("Control", "ALS"))
  
  #Generate ROC objects
  roc_results[[t_name]] = list(
    roc_RF     = roc(df$Condition, df$Potential_ALS_Signature_RF, direction = "<", quiet = TRUE),
    roc_Jensen = roc(df$Condition, df$ALS_Jensen, direction = "<", quiet = TRUE),
    roc_KEGG   = roc(df$Condition, df$ALS_KEGG, direction = "<", quiet = TRUE)
  )
}

# 3.Extract RF ROCs and calculate AUCs 
roc_list_rf = lapply(roc_results, function(x) x$roc_RF)
auc_values = sapply(roc_list_rf, function(x) as.numeric(auc(x)))

#Labels with AUC for the legend
legend_labels = paste0(names(auc_values), " (AUC = ", sprintf("%.2f", auc_values), ")")
names(legend_labels) = names(auc_values)

#Define exact colors for each tissue
tissue_colors = c(
  "Spinal Cord Cervical" = "#E41A1C", 
  "Spinal Cord Lumbar"   = "#377EB8", 
  "Cerebellum"           = "#4DAF4A", 
  "Cortex Frontal"       = "#984EA3", 
  "Cortex Motor Lateral" = "#FF7F00", 
  "Cortex Motor Medial"  = "#E6C200"  
)

# 4.ROC Plot
ggroc(roc_list_rf, size = 1.2, legacy.axes = TRUE) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "darkgrey") +
  scale_color_manual(values = tissue_colors, labels = legend_labels) +
  labs(
    title = "Validation of Refined ALS Signature",
    subtitle = "Multi-tissue ROC Analysis (ssGSEA Scores)",
    x = "1 - Specificity", 
    y = "Sensitivity", 
    color = "Tissue (AUC)"
  ) +
  theme_bw() +
  theme(
    axis.text = element_text(size = 12, face = "bold", color = "black"),
    axis.title = element_text(size = 14, face = "bold"),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 10, face = "bold"),
    legend.position = c(0.72, 0.22),
    legend.background = element_rect(fill = scales::alpha("white", 0.7), color = "black"),
    plot.title = element_text(size = 16, face = "bold"),
    panel.grid.minor = element_blank(),
    aspect.ratio = 1
  )


# Validation in an independent cervical spinal cord cohort

# 1.Load Data and Metadata
GSE287256_raw_counts = as.data.frame(read.table(paste0(val_dir, "counts_GSE287256.tsv"), header = TRUE, row.names = 1))

Meta_GEO = as.data.frame(read_excel(paste0(val_dir, "Metadata_GSE287256_GEO.xlsx")))
Meta_SRA = as.data.frame(read_csv(paste0(val_dir, "Metadata_GSE287256_SRA.csv"))) %>%
  dplyr::rename(GSM_Full = `Sample Name`)
Meta_Paper = as.data.frame(read_excel(paste0(val_dir, "Metadata_Paper_GSE287256.xlsx")))

Metadata_Merged = merge(Meta_GEO, Meta_SRA, by = "GSM_Full") %>%
  dplyr::select(GSM_Full, Patient_ID, Condition, Donor_ID, Run, tissue) %>%
  inner_join(Meta_Paper, by = c("Donor_ID" = "Subject ID"))

# 2.Gene ID conversion (Ensembl to HGNC)
Conversion_table_BioMart = read_csv("/home/guvega/Documents/Conversion_table_BioMart.csv") %>%
  mutate(ensembl_gene_id_clean = sub("\\..*", "", ensembl_gene_id))

gene_sums = data.frame(Counts = sort(rowSums(GSE287256_raw_counts), decreasing = TRUE))
gene_sums$original_id_with_version = sub("_PAR_Y", "", rownames(gene_sums))
gene_sums$ensembl_gene_id_clean = sub("\\..*", "", gene_sums$original_id_with_version)

merged_genes = merge(gene_sums, Conversion_table_BioMart, by = "ensembl_gene_id_clean", all.x = TRUE) %>%
  filter(!is.na(hgnc_symbol) & hgnc_symbol != "") %>%
  dplyr::arrange(desc(Counts)) %>%
  filter(!duplicated(hgnc_symbol))

CountMatrix_filtrated = GSE287256_raw_counts[merged_genes$original_id_with_version, ]
rownames(CountMatrix_filtrated) = merged_genes$hgnc_symbol

# 3.Normalization and batch effect
dge_val = DGEList(counts = CountMatrix_filtrated)
dge_val = dge_val[filterByExpr(dge_val), , keep.lib.sizes = FALSE]
dge_val = calcNormFactors(dge_val, method = "TMM")

logcounts_val = removeBatchEffect(
  x = edgeR::cpm(dge_val, log = TRUE),
  covariates = model.matrix(~ `Subject Sex`, data = Metadata_Merged)[, -1],
  design = model.matrix(~ Condition, data = Metadata_Merged)
)

# 4.GSVA Scoring 
gsvaPar_val = ssgseaParam(as.matrix(logcounts_val), gene_set)
gsva_val = gsva(gsvaPar_val, verbose = FALSE)

gsva_results_val = as.data.frame(t(as.data.frame(gsva_val)))
gsva_results_val$Run = rownames(gsva_results_val)

Metadata_Merged = merge(Metadata_Merged, gsva_results_val, by = "Run")
Metadata_Merged$Condition = factor(Metadata_Merged$Condition, levels = c("control", "ALS"))

# 5.Plots
y_max_val = max(Metadata_Merged$Potential_ALS_Signature_RF, na.rm = TRUE)

ggplot(Metadata_Merged, aes(x = Condition, y = Potential_ALS_Signature_RF, fill = Condition)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
  geom_jitter(width = 0.15, size = 2.5, alpha = 0.8, shape = 21, color = "black") +
  scale_fill_manual(values = c("control" = "#72A3DC", "ALS" = "#FF9742")) +
  
  stat_compare_means(method = "t.test", 
                     label = "p.format", 
                     label.x = 1.45, 
                     label.y = y_max_val * 1.05, 
                     size = 6,          
                     fontface = "bold") + 
  
  labs(title = "Refined ALS Signature (Independent Cervical Cohort)",
       x = NULL, 
       y = "ssGSEA Score") +
  theme_classic() +
  theme(
    legend.position = "none",
    axis.text = element_text(size = 14, face = "bold", color = "black"), 
    axis.title = element_text(size = 15, face = "bold"),
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold")
  )



# Predictive potential in ALS blood samples 

# 1. Load data and metadata
GSE234297_raw_counts = as.data.frame(read.table(paste0(blood_dir, "GSE234297_raw_counts_GRCh38.p13_NCBI.tsv"), header = TRUE, row.names = 1))

Meta_Paper = as.data.frame(read_excel(paste0(blood_dir, "Metadata_Paper_GSE234297.xlsx"))) %>%
  dplyr::rename(Group = Collection_ID)

Meta_SRA = as.data.frame(read_excel(paste0(blood_dir, "Metadata_SRA_GSE234297.xlsx"))) %>%
  dplyr::select(Run, disease_state, `Sample Name`) %>%
  dplyr::rename(ID = `Sample Name`)

Meta_Blood = as.data.frame(read_excel(paste0(blood_dir, "Metadata_ALS_Blood.xlsx"))) %>%
  mutate(Group = str_remove(Case, "PeripheralBlood_")) %>%
  merge(Meta_SRA, by = "ID")

# Merge, clean, and filter (Remove Case 70 collected post-mortem)
Meta_Final_Blood = merge(Meta_Blood, Meta_Paper, by = "Group") %>%
  mutate(
    Age_of_onset = round(as.numeric(Age_of_onset), 2),
    Disease_duration_months = round(as.numeric(Disease_duration_months), 2),
    Collection_point = round(as.numeric(Collection_point), 2)
  ) %>%
  filter(ID %in% colnames(GSE234297_raw_counts)) %>%
  filter(Collection_point != 1 | is.na(Collection_point)) %>%
  dplyr::rename(Condition = Disease_status)

Meta_Final_Blood$Condition = as.factor(Meta_Final_Blood$Condition)
rownames(Meta_Final_Blood) = Meta_Final_Blood$ID

GSE234297_raw_counts = GSE234297_raw_counts[, colnames(GSE234297_raw_counts) %in% Meta_Final_Blood$ID]

# 2.Gene ID conversion (Entrez to HGNC)
Conversion_table_BioMart = read_csv(paste0(main_dir, "Conversion_table_BioMart.csv"))

gene_sums = data.frame(Counts = sort(rowSums(GSE234297_raw_counts), decreasing = TRUE))
gene_sums$entrezgene_id = rownames(gene_sums)

merged_genes = merge(gene_sums, Conversion_table_BioMart, by = "entrezgene_id", all.x = TRUE) %>%
  filter(!is.na(hgnc_symbol) & hgnc_symbol != "") %>%
  dplyr::arrange(desc(Counts)) %>%
  filter(!duplicated(hgnc_symbol))

CountMatrix_blood_filtrated = GSE234297_raw_counts[as.character(merged_genes$entrezgene_id), ]
rownames(CountMatrix_blood_filtrated) = merged_genes$hgnc_symbol

# 3.Normalization and batch effect
dge_blood = DGEList(counts = CountMatrix_blood_filtrated)
dge_blood = dge_blood[filterByExpr(dge_blood), , keep.lib.sizes = FALSE]
dge_blood = calcNormFactors(dge_blood, method = "TMM")

logcounts_blood = as.data.frame(removeBatchEffect(
  x = edgeR::cpm(dge_blood, log = TRUE),
  batch = NULL,
  covariates = model.matrix(~ GC_content + Sex, data = Meta_Final_Blood)[, -1],
  design = model.matrix(~ Condition, data = Meta_Final_Blood)
))

# 4.GSVA Scoring 
gsvaPar_blood = ssgseaParam(as.matrix(logcounts_blood), gene_set)
gsva_blood = gsva(gsvaPar_blood, verbose = FALSE)

gsva_results_blood = as.data.frame(t(as.data.frame(gsva_blood)))
gsva_results_blood$ID = rownames(gsva_results_blood)

Meta_Final_Blood = merge(Meta_Final_Blood, gsva_results_blood, by = "ID")
Meta_Final_Blood$Condition = factor(Meta_Final_Blood$Condition, levels = c("Control", "sALS"))

# 5.plots
y_max_blood = max(Meta_Final_Blood$Potential_ALS_Signature_RF, na.rm = TRUE)

ggplot(Meta_Final_Blood, aes(x = Condition, y = Potential_ALS_Signature_RF, fill = Condition)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
  geom_jitter(width = 0.15, size = 2.5, alpha = 0.8, shape = 21, color = "black") +
  scale_fill_manual(values = c("Control" = "#72A3DC", "sALS" = "#FF9742")) +
  
  stat_compare_means(method = "t.test", 
                     label = "p.format", 
                     label.x = 1.45, 
                     label.y = y_max_blood * 1.05, 
                     size = 6,          
                     fontface = "bold") + 
  
  labs(title = "Refined ALS Signature (Blood Cohort)",
       x = NULL, 
       y = "ssGSEA Score") +
  theme_classic() +
  theme(
    legend.position = "none",
    axis.text = element_text(size = 14, face = "bold", color = "black"), 
    axis.title = element_text(size = 15, face = "bold"),
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold")
  )


# Survival prognostic value of the signature

# 1.Prepare survival data 
df_survival_als = meta_spinalcord_cervical %>%
  filter(Condition == "ALS", `Disease Duration in Months` != "Unknown") %>%
  mutate(
    Duration = as.numeric(gsub("~", "", `Disease Duration in Months`)),
    vitalStatus = 1
  ) %>%
  filter(!is.na(Duration))

# 2.Iterate over percentiles 
percentiles = c(0.15, 0.20, 0.25, 0.30, 0.33, 0.40)
surv_plots = list()

for (p in percentiles) {
  plow = quantile(df_survival_als$Potential_ALS_Signature_RF, probs = p, na.rm = TRUE)
  phigh = quantile(df_survival_als$Potential_ALS_Signature_RF, probs = 1 - p, na.rm = TRUE)
  
  df_filtered = df_survival_als %>%
    mutate(
      RiskGroup = case_when(
        Potential_ALS_Signature_RF <= plow ~ "Low Expression",
        Potential_ALS_Signature_RF >= phigh ~ "High Expression",
        TRUE ~ "Middle"
      )
    ) %>%
    filter(RiskGroup != "Middle") %>%
    mutate(RiskGroup = factor(RiskGroup, levels = c("High Expression", "Low Expression")))
  
  fit = survfit(Surv(Duration, vitalStatus) ~ RiskGroup, data = df_filtered)
  
  surv_plots[[paste0("P_", p * 100)]] = ggsurvplot(
    fit, 
    data = df_filtered,
    pval = TRUE,
    risk.table = TRUE,
    title = "Survival Analysis: Cervical ALS Patients",
    subtitle = paste0("Percentile used: ", p * 100, "% (p", p, ")"), 
    xlab = "Months from Onset to Death",
    legend.title = "Refined Signature",
    legend.labs = c("High Score", "Low Score"),
    palette = c("#E41A1C", "#377EB8"),
    font.subtitle = c(12, "italic", "grey30"),
    ggtheme = theme_classic()
  )
}

# 3.Print all 
arrange_ggsurvplots(surv_plots, print = TRUE, ncol = 1, nrow = 1)



# Literature ALS signatures benchmarking

#Select specific tissues for benchmarking
target_tissues_comp = c("Spinal Cord Cervical", "Spinal Cord Lumbar")
comparison_plots = list()

for (t_name in target_tissues_comp) {
  
  # 1.Prepare data from existing roc_results
  roc_comp_list = list(
    "Refined ALS Signature" = roc_results[[t_name]]$roc_RF,
    "Jensen ALS Signature"  = roc_results[[t_name]]$roc_Jensen,
    "KEGG ALS Pathway"      = roc_results[[t_name]]$roc_KEGG
  )
  
  # 2.Extract AUC and format labels
  auc_comp = sapply(roc_comp_list, function(x) as.numeric(auc(x)))
  legend_comp_labels = paste0(names(auc_comp), " (AUC = ", sprintf("%.2f", auc_comp), ")")
  
  # 3.Generate ROC plot
  comparison_plots[[t_name]] = ggroc(roc_comp_list, size = 1.2, legacy.axes = TRUE) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "darkgrey") +
    scale_color_manual(
      values = c(
        "Refined ALS Signature" = "#D7191C", 
        "Jensen ALS Signature"  = "#1E90FF", 
        "KEGG ALS Pathway"      = "#FFB000"
      ),
      labels = legend_comp_labels
    ) +
    labs(
      title = paste("Signature comparison:", t_name),
      x = "1 - Specificity", 
      y = "Sensitivity", 
      color = "Signature (AUC)"
    ) +
    theme_bw() + 
    theme(
      axis.text = element_text(size = 12, face = "bold", color = "black"),
      axis.title = element_text(size = 14, face = "bold"),
      legend.text = element_text(size = 10, face = "bold"),
      legend.title = element_text(size = 11, face = "bold"),
      legend.position = c(0.68, 0.20),
      legend.background = element_rect(fill = scales::alpha("white", 0.8), color = "black"),
      plot.title = element_text(size = 15, face = "bold"),
      panel.grid.minor = element_blank(),
      aspect.ratio = 1 
    )
}

# 4.Plots
print(comparison_plots[["Spinal Cord Cervical"]])
print(comparison_plots[["Spinal Cord Lumbar"]])