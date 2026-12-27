#R Packages
library(dplyr)
library(readr)
library(readxl)
library(edgeR)
library(ggplot2)

G93A_dir = "path_to_input"
G85R_dir = "path_to_input"
main_dir = "path_to_input"

#Ensembl ID - MGI symbol conversion table
Conversion_table_BioMart = read_csv(paste0(main_dir, "Conversion_table_BioMart_mouse.csv"), show_col_types = FALSE)
Conversion_table_BioMart$...1 = NULL
Conversion_table_BioMart$ensembl_gene_id_clean = sub("\\..*", "", Conversion_table_BioMart$ensembl_gene_id)

#Map Ensembl IDs to MGI symbols. When a symbol is duplicated, keep the most expressed ID
convert_to_mgi = function(CountMatrix) {
  rows_dataframe = data.frame(Counts = sort(rowSums(CountMatrix), decreasing = TRUE))
  rows_dataframe$original_id_with_version = sub("_PAR_Y", "", rownames(rows_dataframe))
  rows_dataframe$ensembl_gene_id_clean = sub("\\..*", "", rows_dataframe$original_id_with_version)

  merged_data = merge(rows_dataframe, Conversion_table_BioMart, by = "ensembl_gene_id_clean", all.x = TRUE)
  merged_data = subset(merged_data, !is.na(mgi_symbol) & mgi_symbol != "")
  merged_data = merged_data %>% dplyr::arrange(desc(Counts))
  merged_data_filtrated = merged_data[!duplicated(merged_data$mgi_symbol), ]

  CountMatrix_filtrated = CountMatrix[merged_data_filtrated$original_id_with_version, ]
  rownames(CountMatrix_filtrated) = merged_data_filtrated$mgi_symbol
  CountMatrix_filtrated
}

#Ribosomal gene sets (mouse)
RPS_genes = c("Rps7","Rps11","Rps4x","Rps9","Rps19","Rps3a","Rps15a","Rps25","Rps3","Rps8",
              "Rps18","Rps5","Rps24","Rps17","Rps29","Rps27","Rps10","Rps16","Rps23","Rps13",
              "Rps20","Rps6","Rps15","Rpsa","Rps27l","Rps28","Rps12","Rps2","Rps21","Rps14",
              "Rps26","Rps27a")

RPL_genes = c("Rpl39","Rpl17","Rpl13","Rpl26","Rpl3","Rpl10a","Rpl18","Rpl27","Rpl7a","Rpl13a",
              "Rpl7","Rpl6","Rpl35","Rpl4","Rpl12","Rpl8","Rpl30","Rpl15","Rpl34","Rpl18a",
              "Rpl29","Rpl32","Rpl14","Rpl19","Rpl21","Rpl27a","Rpl11","Rpl38","Rpl22","Rpl10",
              "Rpl28","Rpl36","Rpl5","Rplp0","Rpl23a","Rpl9","Rpl24","Rplp2","Rplp1","Rpl23",
              "Rpl31","Rpl35a","Rpl37a","Rpl36a")

#Volcano plot with RPL / RPS genes highlighted
gene_fill   = c(RPL = "#34A5BA", RPS = "#FB7C3A", Other = "#B1B1B1")
gene_border = c(RPL = "#1e9bb3", RPS = "#fb6e25", Other = "darkgray")

plot_volcano = function(DE, title) {
  DE = DE %>%
    mutate(
      Ribosomal = ifelse(mgi_symbol %in% RPL_genes, "RPL", ifelse(mgi_symbol %in% RPS_genes, "RPS", "Other")),
      Significant = ifelse(PValue < 0.05, "YES", "NO")
    ) %>%
    dplyr::arrange(desc(Ribosomal))

  ggplot() +
    geom_point(data = DE %>% filter(Significant == "YES"), aes(x = logFC, y = -log10(PValue)),
               color = "#BFBFBF", size = 0.75) +
    geom_point(data = DE %>% filter(Significant == "NO"), aes(x = logFC, y = -log10(PValue)),
               color = "lightgrey", size = 0.75) +
    geom_point(data = DE %>% filter(Ribosomal != "Other"),
               aes(x = logFC, y = -log10(PValue), fill = Ribosomal, color = Ribosomal),
               shape = 21, stroke = 0.6, size = 2) +
    scale_fill_manual(values = gene_fill, name = "Gene Type") +
    scale_color_manual(values = gene_border, guide = "none") +
    scale_y_continuous(breaks = seq(0, max(-log10(DE$PValue)), by = 2.5)) +
    labs(x = "log2FoldChange", y = "-log10(pvalue)", title = title) +
    theme_minimal(base_size = 20) +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.line = element_line(color = "grey"),
      legend.text = element_text(size = 20),
      legend.title = element_text(size = 20)
    ) +
    geom_vline(xintercept = 0, color = "gray", size = 0.5) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray", size = 0.5)
}


# SOD1 G93A – Spinal cord


## Data loading

#Load GSE43879 data
G93A_CountMatrix = as.data.frame(read.table(paste0(G93A_dir, "counts_SOD1_G93A.tsv"), header = TRUE, row.names = 1))

TIMEPOINTS = c("4wk", "8wk", "12wk", "17wk")

Metadata_G93A = as.data.frame(read_excel(paste0(G93A_dir, "Metadata_SOD1_G93A.xlsx"))) %>%
  dplyr::select(Run, `genotype/variation`, timepoint, gender) %>%
  mutate(Condition = case_when(
    grepl("WT",     `genotype/variation`) ~ "CONTROL",
    grepl("mutant", `genotype/variation`) ~ "SOD1",
    TRUE ~ NA_character_))
Metadata_G93A$Condition = factor(Metadata_G93A$Condition, levels = c("CONTROL", "SOD1"))
Metadata_G93A$timepoint = factor(Metadata_G93A$timepoint, levels = TIMEPOINTS)

#Timepoint x condition group (DE design)
Metadata_G93A$WEEKS_CONDITION = factor(
  paste0(Metadata_G93A$timepoint, "_", Metadata_G93A$Condition),
  levels = paste0(rep(TIMEPOINTS, each = 2), "_", c("CONTROL", "SOD1")))

#Align metadata with count matrix
Metadata_G93A = Metadata_G93A[match(colnames(G93A_CountMatrix), Metadata_G93A$Run), ]
stopifnot(identical(Metadata_G93A$Run, colnames(G93A_CountMatrix)))

#Map Ensembl IDs to MGI symbols
G93A_CountMatrix_filtrated = convert_to_mgi(G93A_CountMatrix)

#Metadata
print(as.data.frame.matrix(table(Metadata_G93A$Condition, Metadata_G93A$timepoint)))


## DE Analysis

#Create DGEList
dge = DGEList(counts = G93A_CountMatrix_filtrated, samples = Metadata_G93A)
dge = dge[filterByExpr(dge), , keep.lib.sizes = FALSE]

#TMM Normalization
dge = calcNormFactors(dge, method = "TMM")

#Design matrix: one coefficient per timepoint x condition group
designMat = model.matrix(~ 0 + WEEKS_CONDITION, data = Metadata_G93A)

#Estimate dispersion and fit model
dge = estimateDisp(dge, designMat)
fit = glmQLFit(dge, designMat)

#Define contrast: SOD1 vs CONTROL at 17 weeks
cont.matrix = makeContrasts(
  SOD1_vs_CTL_17wks = WEEKS_CONDITION17wk_SOD1 - WEEKS_CONDITION17wk_CONTROL,
  levels = designMat
)

#Statistical testing
G93A_17wks_DE = glmQLFTest(fit, contrast = cont.matrix[, "SOD1_vs_CTL_17wks"])$table %>%
  mutate(
    FDR = p.adjust(PValue, method = "BH"),
    mgi_symbol = rownames(.)
  )


## Volcano plot (Figure 5B)

plot_volcano(G93A_17wks_DE, "Spinal cord \nSOD1 G93A vs WT (17 weeks) - GSE43879")


# SOD1 G85R – Motor neuron bodies


## Data loading

#Load GSE38820 data
G85R_CountMatrix = as.data.frame(read.table(paste0(G85R_dir, "counts_unstranded_SOD1.tsv"), header = TRUE, row.names = 1))

Metadata_G85R = as.data.frame(read_excel(paste0(G85R_dir, "Metadata_SOD1_mice.xlsx"))) %>%
  dplyr::select(Run, AGE, `genotype/variation`) %>%
  mutate(Condition = case_when(
    grepl("wildtype",   `genotype/variation`) ~ "CONTROL",
    grepl("transgenic", `genotype/variation`) ~ "SOD1",
    TRUE ~ NA_character_))
Metadata_G85R$Condition = factor(Metadata_G85R$Condition, levels = c("CONTROL", "SOD1"))

#Align metadata with count matrix
Metadata_G85R = Metadata_G85R[match(colnames(G85R_CountMatrix), Metadata_G85R$Run), ]
stopifnot(identical(Metadata_G85R$Run, colnames(G85R_CountMatrix)))

#Map Ensembl IDs to MGI symbols
G85R_CountMatrix_filtrated = convert_to_mgi(G85R_CountMatrix)

#Metadata
print(Metadata_G85R %>% dplyr::count(Condition, name = "Mice"))


## DE Analysis

#Create DGEList
dge = DGEList(counts = G85R_CountMatrix_filtrated, samples = Metadata_G85R)
dge = dge[filterByExpr(dge), , keep.lib.sizes = FALSE]

#TMM Normalization
dge = calcNormFactors(dge, method = "TMM")

#Design matrix
designMat = model.matrix(~ 0 + Condition, data = Metadata_G85R)

#Estimate dispersion and fit model
dge = estimateDisp(dge, designMat)
fit = glmQLFit(dge, designMat)

#Define contrast
cont.matrix = makeContrasts(
  SOD1_vs_CTL = ConditionSOD1 - ConditionCONTROL,
  levels = designMat
)

#Statistical testing
G85R_DE = glmQLFTest(fit, contrast = cont.matrix[, "SOD1_vs_CTL"])$table %>%
  mutate(
    FDR = p.adjust(PValue, method = "BH"),
    mgi_symbol = rownames(.)
  )


## Volcano plot (Figure 5C)

plot_volcano(G85R_DE, "Lumbar spinal cord - Motor neuron bodies\nSOD1 G85R vs WT (12weeks) - GSE38820")
