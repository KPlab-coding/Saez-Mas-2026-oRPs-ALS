# Data loading
#R Packages
library(readxl)
library(dplyr)
library(edgeR)
library(ggplot2)
library(fgsea)
library(msigdbr)
library(openxlsx)
library(patchwork) 

NYGC_dir = "path_to_input"


#Load metadata and set identifiers
FINAL_METADATA_COMPLETE_for_analysis = as.data.frame(read_excel(paste0(NYGC_dir, "FINAL_METADATA_COMPLETE_for_analysis.xlsx")))
rownames(FINAL_METADATA_COMPLETE_for_analysis) = FINAL_METADATA_COMPLETE_for_analysis$Run

#Clean age and define factors
FINAL_METADATA_COMPLETE_for_analysis = FINAL_METADATA_COMPLETE_for_analysis %>% 
  mutate(`Age at Death` = ifelse(`Age at Death` == "90 or Older", 90, `Age at Death`)) %>% 
  mutate(`Age at Death` = as.numeric(`Age at Death`))

FINAL_METADATA_COMPLETE_for_analysis$tissue = as.factor(FINAL_METADATA_COMPLETE_for_analysis$tissue)
FINAL_METADATA_COMPLETE_for_analysis$Condition = as.factor(FINAL_METADATA_COMPLETE_for_analysis$Condition)
FINAL_METADATA_COMPLETE_for_analysis$library_preparation_method = as.factor(FINAL_METADATA_COMPLETE_for_analysis$library_preparation_method)
FINAL_METADATA_COMPLETE_for_analysis$Sex = as.factor(FINAL_METADATA_COMPLETE_for_analysis$Sex)
FINAL_METADATA_COMPLETE_for_analysis$Age_Squared = FINAL_METADATA_COMPLETE_for_analysis$`Age at Death`^2

#Load gene counts
Raw_CountMatrix_AllData = as.data.frame(read_excel(paste0(NYGC_dir,"Raw_CountMatrix_AllData_GeneNames.xlsx")))
rownames(Raw_CountMatrix_AllData) = Raw_CountMatrix_AllData$Genes
Raw_CountMatrix_AllData$Genes = NULL


# DE analysis - Ribosomal Signature

tissues_to_analyze = c("Spinal Cord Cervical", "Cerebellum")
de_results_list = list()
volcano_plots = list()

#Configuration
pvalue_threshold = -log10(0.05)
RPS_genes = c("RPS7","RPS11","RPS4X","RPS9","RPS19","RPS3A","RPS15A","RPS25","RPS3","RPS8","RPS18","RPS5","RPS24","RPS17","RPS29","RPS27","RPS10","RPS16","RPS23","RPS13","RPS20","RPS6","RPS15","RPSA","RPS27L","RPS28","RPS12","RPS2","RPS21","RPS14","RPS26","RPS27A")

RPL_genes = c("RPL39","RPL17","RPL13","RPL26","RPL3","RPL10A","RPL18","RPL27","RPL7A","RPL13A","RPL7","RPL6","RPL35","RPL4","RPL12","RPL8","RPL30","RPL15","RPL34","RPL18A","RPL29","RPL32","RPL14","RPL19","RPL21","RPL27A","RPL11","RPL38","RPL22","RPL10","RPL28","RPL36","RPL5","RPLP0","RPL23A","RPL9","RPL24","RPLP2","RPLP1","RPL23","RPL31","RPL35A","RPL37A","RPL36A") 

gene_fill = c(RPL = "#34A5BA", RPS = "#FB7C3A", Other = "#B1B1B1")
gene_border = c(RPL = "#1e9bb3", RPS = "#fb6e25", Other = "darkgray")

for (current_tissue in tissues_to_analyze) {
  
  #Filter metadata and counts for current tissue
  FINAL_METADATA_subset = FINAL_METADATA_COMPLETE_for_analysis %>% filter(tissue == current_tissue)
  Raw_CountMatrix_subset = Raw_CountMatrix_AllData[, colnames(Raw_CountMatrix_AllData) %in% FINAL_METADATA_subset$Run]
  Raw_CountMatrix_subset = Raw_CountMatrix_subset[, rownames(FINAL_METADATA_subset)]
  
  #DGEList
  dge = DGEList(counts = Raw_CountMatrix_subset, samples = FINAL_METADATA_subset)
  dge = dge[filterByExpr(dge), , keep.lib.sizes=F]
  dge = calcNormFactors(dge, method = "TMM")
  
  #Design matrix and contrast
  designMat = model.matrix(~ 0 + Condition + `Age at Death` + Age_Squared + library_preparation_method + Sex, data = FINAL_METADATA_subset) 
  colnames(designMat) = make.names(colnames(designMat))
  
  dge = estimateDisp(dge, designMat)
  fit = glmQLFit(dge, designMat)
  
  #Explicit contrast ALS vs Control
  contrast_matrix = makeContrasts(Comparison = ConditionALS - ConditionControl, levels = designMat)
  results = glmQLFTest(fit, contrast = contrast_matrix[,"Comparison"])
  
  #Formatting
  results_DE = results$table
  results_DE$FDR = p.adjust(results_DE$PValue, method="BH")
  results_DE$hgnc_symbol = rownames(results_DE)
  results_DE = results_DE %>%
    mutate(Ribosomal = ifelse(hgnc_symbol %in% RPL_genes, "RPL", ifelse(hgnc_symbol %in% RPS_genes, "RPS", "Other"))) %>%
    mutate(Significant = ifelse(PValue < 0.05, "YES", "NO")) %>%
    dplyr::arrange(desc(Ribosomal))
  
  de_results_list[[current_tissue]] = results_DE
  
  #Individual volcano 
  volcano_plots[[current_tissue]] = ggplot() +
    geom_point(data = results_DE %>% filter(Significant == "YES"), aes(x = logFC, y = -log10(PValue)), color = "#BFBFBF", size = 0.7) +
    geom_point(data = results_DE %>% filter(Significant == "NO"), aes(x = logFC, y = -log10(PValue)), color = "lightgrey", size = 0.7) +
    geom_point(data = results_DE %>% filter(Ribosomal != "Other"), aes(x = logFC, y = -log10(PValue), fill = Ribosomal, color = Ribosomal), shape = 21, stroke = 0.5, size = 1.8) +
    scale_fill_manual(values = gene_fill) +
    scale_color_manual(values = gene_border, guide = "none") +
    scale_x_continuous(limits = c(-4,4)) +
    labs(x = "log2(FoldChange)", y = "-log10(pvalue)", title = current_tissue) +
    theme_minimal(base_size = 12) +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.line   = element_line(color = "grey"),
          axis.title = element_text(size = 20, color = "black"),
          axis.text = element_text(size = 20, color = "black"),
          legend.title = element_text(size = 20, color = "black"),
          legend.text = element_text(size = 20, color = "black")) +
    geom_vline(xintercept = 0, color = "gray", linewidth = 0.4) +
    geom_hline(yintercept = pvalue_threshold, linetype = "dashed", color = "gray", linewidth = 0.4)
}

#Plot
volcano_plots[["Spinal Cord Cervical"]]
volcano_plots[["Cerebellum"]]



# GSEA Analysis
#Ranked gene list for Cervical
cerv_de = de_results_list[["Spinal Cord Cervical"]]
gene_list = sort(na.omit(setNames(cerv_de$logFC, cerv_de$hgnc_symbol)), decreasing = T)

#Load GO sets
go_bp = msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:BP") %>% split(x = .$gene_symbol, f = .$gs_name)
go_cc = msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:CC") %>% split(x = .$gene_symbol, f = .$gs_name)

#Run fgsea
res_bp = fgsea(go_bp, gene_list, minSize = 10, maxSize = 1600, nPermSimple = 10000)
res_cc = fgsea(go_cc, gene_list, minSize = 10, maxSize = 1600, nPermSimple = 10000)

#Top 10 Positive NES
top10_bp = res_bp %>% 
  as_tibble() %>% 
  filter(NES > 0) %>% 
  arrange(desc(NES)) %>% 
  head(10) %>% 
  mutate(
    pathway = gsub("GOBP_", "", pathway),
    pathway = gsub("_", " ", pathway),
    pathway = stringr::str_to_sentence(pathway)
  )

top10_cc = res_cc %>% 
  as_tibble() %>% 
  filter(NES > 0) %>% 
  arrange(desc(NES)) %>% 
  head(10) %>% 
  mutate(
    pathway = gsub("GOCC_", "", pathway),
    pathway = gsub("_", " ", pathway),
    pathway = stringr::str_to_sentence(pathway)
  )

# ------------------------------------------------------------------------------
#Define a shared theme for pathways 
pathway_theme = theme_minimal(base_size = 16) + 
  theme(
    plot.title = element_text(size = 18, face = "bold", margin = ggplot2::margin(b = 20)),
    axis.title = element_text(size = 14, face = "bold", color = "black"),
    axis.text = element_text(size = 12, color = "black"),
    axis.text.y = element_text(size = 14, face = "bold", color = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.line.x = element_line(color = "grey")
  )

#Biological processes plot
plot_bp = ggplot(top10_bp, aes(x = NES, y = reorder(pathway, NES))) +
  geom_bar(stat = "identity", fill = "#9ECAE1", color = "black", width = 0.75) +
  labs(title = "GO: BP", x = "Normalized Enrichment Score (NES)", y = "") + 
  pathway_theme

#Cellular component plot
plot_cc = ggplot(top10_cc, aes(x = NES, y = reorder(pathway, NES))) +
  geom_bar(stat = "identity", fill = "#9ECAE1", color = "black", width = 0.75) +
  labs(title = "GO:CC", x = "Normalized Enrichment Score (NES)", y = "") + 
  pathway_theme

#Plots
plot_bp  
plot_cc


