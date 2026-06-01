#R Packages
library(readxl)
library(readr)
library(edgeR)
library(ggplot2)
library(dplyr)
library(ggbiplot)
library(GSVA)
library(writexl)
library(ggsignif)
library(tidyverse)

dba_dir = "path_to_input"
main_dir = "path_to_input"

#Load DBA data
CountMatrix = read.table(paste0(dba_dir, "GSE119954_raw_counts_GRCh38.p13_NCBI.tsv"), header = TRUE, row.names = 1)

Metadata_DBA = read_delim(paste0(dba_dir, "Metada_DBA.csv"), delim = ";", trim_ws = TRUE, show_col_types = FALSE) %>% 
  column_to_rownames("Sample")

Conversion_table_BioMart = read_csv(paste0(main_dir, "Conversion_table_BioMart.csv"), show_col_types = FALSE) %>% 
  mutate(entrezgene_id = as.character(entrezgene_id))

#Filter and map gene na,es
CountMatrix_filtrated = CountMatrix %>%
  rownames_to_column("entrezgene_id") %>%
  inner_join(dplyr::select(Conversion_table_BioMart, entrezgene_id, hgnc_symbol), by = "entrezgene_id") %>%
  filter(!is.na(hgnc_symbol), hgnc_symbol != "") %>%
  mutate(TotalCounts = rowSums(across(where(is.numeric)))) %>%
  arrange(desc(TotalCounts)) %>%
  distinct(hgnc_symbol, .keep_all = TRUE) %>%
  dplyr::select(-entrezgene_id, -TotalCounts) %>%
  column_to_rownames("hgnc_symbol")

#Metadata Check 
cat("Patients in each dondition:\n")
print(
  Metadata_DBA %>%
    dplyr::count(Condition, name = "Patients")
)



# DE Analysis

#Align metadata with count matrix 
Metadata_DBA$Sample = rownames(Metadata_DBA)
Metadata_DBA = Metadata_DBA[match(colnames(CountMatrix_filtrated), Metadata_DBA$Sample), ]
stopifnot(all(colnames(CountMatrix_filtrated) == Metadata_DBA$Sample))

#Create DGEList 
dge = DGEList(counts = CountMatrix_filtrated, samples = Metadata_DBA)
dge = dge[filterByExpr(dge), , keep.lib.sizes = FALSE]

#Normalization
# TMM Normalization
dge = calcNormFactors(dge, method = "TMM")

#Design matrix
Metadata_DBA$Condition = as.factor(Metadata_DBA$Condition)
designMat = model.matrix(~ 0 + Condition, data = Metadata_DBA)

#Estimate dispersion and fit model
dge = estimateDisp(dge, designMat)
fit = glmQLFit(dge, designMat)

#Define contrast
cont.matrix = makeContrasts(
  DBA_vs_Control = ConditionDBA - ConditionControl,
  levels = designMat
)

#Statistical testing
DBA_vs_Control_DE = glmQLFTest(fit, contrast = cont.matrix[, "DBA_vs_Control"])$table %>%
  mutate(
    FDR = p.adjust(PValue, method = "BH"),
    hgnc_symbol = rownames(.)
  )



# Volcano plot

#Prepare data
p_threshold = -log10(0.05)

#Ribosomal gene sets
rps_list = c("RPS7","RPS11","RPS4X","RPS9","RPS19","RPS3A","RPS15A","RPS25",
             "RPS3","RPS8","RPS18","RPS5","RPS24","RPS17","RPS29","RPS27",
             "RPS10","RPS16","RPS23","RPS13","RPS20","RPS6","RPS15","RPSA",
             "RPS27L","RPS28","RPS12","RPS2","RPS21","RPS14","RPS26","RPS27A")

rpl_list = c("RPL39","RPL17","RPL13","RPL26","RPL3","RPL10A","RPL18","RPL27",
             "RPL7A","RPL13A","RPL7","RPL6","RPL35","RPL4","RPL12","RPL8",
             "RPL30","RPL15","RPL34","RPL18A","RPL29","RPL32","RPL14","RPL19",
             "RPL21","RPL27A","RPL11","RPL38","RPL22","RPL10","RPL28","RPL36",
             "RPL5","RPLP0","RPL23A","RPL9","RPL24","RPLP2","RPLP1","RPL23",
             "RPL31","RPL35A","RPL37A","RPL36A")

plot_df = DBA_vs_Control_DE %>%
  mutate(
    Ribosomal = case_when(
      hgnc_symbol %in% rpl_list ~ "RPL",
      hgnc_symbol %in% rps_list ~ "RPS",
      TRUE ~ "Other"
    ),
    Significant = ifelse(PValue < 0.05, "YES", "NO")
  ) %>%
  arrange(desc(Ribosomal))

gene_colors = c(RPL = "#34A5BA", RPS = "#FB7C3A", Other = "#B1B1B1")
border_colors = c(RPL = "#1e9bb3", RPS = "#fb6e25", Other = "darkgray")

#Volcano plot
ggplot(plot_df, aes(x = logFC, y = -log10(PValue))) +
  geom_point(data = filter(plot_df, Significant == "YES" & Ribosomal == "Other"),
             color = "#BFBFBF", size = 0.75) +
  geom_point(data = filter(plot_df, Significant == "NO" & Ribosomal == "Other"),
             color = "lightgrey", size = 0.75) +
  geom_point(data = filter(plot_df, Ribosomal != "Other"),
             aes(fill = Ribosomal, color = Ribosomal),
             shape = 21, stroke = 0.6, size = 2) +
  
  scale_fill_manual(values = gene_colors, name = "Gene Type") +
  scale_color_manual(values = border_colors, guide = "none") +
  scale_y_continuous(breaks = seq(0, max(-log10(plot_df$PValue), na.rm = TRUE), by = 2.5)) +
  geom_vline(xintercept = 0, color = "gray", size = 0.5) +
  geom_hline(yintercept = p_threshold, linetype = "dashed", color = "gray", size = 0.5) +
  labs(x = "log2FoldChange", y = "-log10(pvalue)", title = "DBA Patients vs Control") +
  theme_minimal(base_size = 20) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "grey"),
    legend.position = "right"
  )
