#Load directories
MEFs_dir = "path_to_input"

#Load R packages
library(dplyr)
library(tibble)
library(edgeR)
library(limma)      
library(ggplot2)
library(ggrepel)
library(stringr)
library(fgsea)
library(msigdbr)

#Load count matrix
MEFs_LOX_CountMatrix = as.data.frame(read.table(paste0(MEFs_dir, "CountMatrix_filtered_MEFs_LOX.tsv"), header = TRUE, row.names = 1))

# ==============================================================================
#METADATA PREPARATION
# ==============================================================================
samples = colnames(MEFs_LOX_CountMatrix)

#Create annotation data frame based on sample names
Metadata = data.frame(
  Sample = samples,
  Condition = ifelse(grepl("LOX.*OHT", samples), "LOX_OHT",
                     ifelse(grepl("LOX", samples), "LOX", NA))
)

rownames(Metadata) = Metadata$Sample

Metadata$Condition = factor(Metadata$Condition, levels = c("LOX", "LOX_OHT"))

# =============================================================================
#EXPLORATORY DATA ANALYSIS (EDA)
# ==============================================================================

#Create the DGEList object
dge = DGEList(counts = MEFs_LOX_CountMatrix, samples = Metadata)

#Filter low expressed genes
keep = filterByExpr(dge)
dge = dge[keep, , keep.lib.sizes = FALSE]

# ------------------------------------------------------------------------------
# PLOT 1: Library sizes
# ------------------------------------------------------------------------------
barplot(dge$samples$lib.size / 1e06, las = 2, ann = FALSE, cex.names = 0.75)
mtext(side = 2, text = "Library size (millions)", line = 3, cex = 1.5)
title("Barplot of Library Sizes")

# ------------------------------------------------------------------------------
# PLOT 2: Distribution boxplots
# ------------------------------------------------------------------------------
#Get log2 counts per million
logcounts = edgeR::cpm(dge, log = TRUE)

boxplot(logcounts, xlab = "", ylab = "Log2 counts per million", las = 2, xaxt = "n", cex.axis = 1.5)
abline(h = median(logcounts), col = "blue", lwd = 2) 
title("Boxplots of logCPMs", cex.main = 2)

# ------------------------------------------------------------------------------
# PLOT 3: PCA 
# ------------------------------------------------------------------------------
#Perform PCA analysis on the CPMs
pca_analysis = prcomp(t(logcounts))

#Convert PCA results to a data frame and merge condition securely
pca_data = as.data.frame(pca_analysis$x)
pca_data$Condition = Metadata$Condition[match(rownames(pca_data), rownames(Metadata))]

#Generate PCA plot
p_pca = ggplot(pca_data, aes(x = PC1, y = PC2, color = Condition)) + 
  geom_point(size = 3) + 
  labs(
    title = "PCA of Transformed CPMs", 
    x = "Principal Component 1", 
    y = "Principal Component 2",
    color = "Condition"
  ) +
  theme_minimal(base_size = 14) + 
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    axis.text = element_text(size = 12), 
    axis.title = element_text(size = 14)
  )

print(p_pca)


# DIFFERENTIAL EXPRESSION ANALYSIS (edgeR)

#Ensure metadata matches count matrix columns exactly
Metadata = Metadata[match(colnames(MEFs_LOX_CountMatrix), Metadata$Sample), ]
stopifnot(all(colnames(MEFs_LOX_CountMatrix) == Metadata$Sample))

#Initialize DGEList
dge = DGEList(counts = MEFs_LOX_CountMatrix, samples = Metadata) 

#Filter low expressed genes and normalize
keep = filterByExpr(dge)
dge = dge[keep, , keep.lib.sizes = FALSE]
dge = calcNormFactors(dge, method = "TMM")

#DESIGN MATRIX & MODEL FITTING
Metadata$Condition = factor(Metadata$Condition)

#Design matrix 
designMat = model.matrix(~ 0 + Condition, data = Metadata) 

#Estimate dispersions and fit the model
dge = estimateDisp(dge, designMat)
fit = glmQLFit(dge, designMat)

#Define the contrast: LOX_OHT vs LOX
contrastMat = makeContrasts(
  LOX_OHT_vs_LOX_CTRL = ConditionLOX_OHT - ConditionLOX,
  levels = designMat
)

#Make the contrast
LOX_OHT_vs_LOX_CTRL = glmQLFTest(fit, contrast = contrastMat[,"LOX_OHT_vs_LOX_CTRL"])

#Extract table, adjust p-values, and set gene symbols
LOX_OHT_vs_LOX_CTRL_DE = LOX_OHT_vs_LOX_CTRL$table
LOX_OHT_vs_LOX_CTRL_DE$FDR = p.adjust(LOX_OHT_vs_LOX_CTRL_DE$PValue, method="BH")
LOX_OHT_vs_LOX_CTRL_DE$mgi_symbol = rownames(LOX_OHT_vs_LOX_CTRL_DE)

#Add threshold
pvalue_threshold = -log10(0.05)

# Define genes of interest
RPS_genes = c("Rps7","Rps11","Rps4x","Rps9","Rps19","Rps3a","Rps15a","Rps25","Rps3","Rps8","Rps18","Rps5","Rps24","Rps17","Rps29","Rps27","Rps10","Rps16","Rps23","Rps13","Rps20","Rps6","Rps15","Rpsa","Rps27l","Rps28","Rps12","Rps2","Rps21","Rps14","Rps26","Rps27a")
RPL_genes = c("Rpl39","Rpl17","Rpl13","Rpl26","Rpl3","Rpl10a","Rpl18","Rpl27","Rpl7a","Rpl13a","Rpl7","Rpl6","Rpl35","Rpl4","Rpl12","Rpl8","Rpl30","Rpl15","Rpl34","Rpl18a","Rpl29","Rpl32","Rpl14","Rpl19","Rpl21","Rpl27a","Rpl11","Rpl38","Rpl22","Rpl10","Rpl28","Rpl36","Rpl5","Rplp0","Rpl23a","Rpl9","Rpl24","Rplp2","Rplp1","Rpl23","Rpl31","Rpl35a","Rpl37a","Rpl36a")

#Compact data formatting
LOX_OHT_vs_LOX_CTRL_DE = LOX_OHT_vs_LOX_CTRL_DE %>%
  mutate(
    Ribosomal = ifelse(mgi_symbol %in% RPL_genes, "RPL", ifelse(mgi_symbol %in% RPS_genes, "RPS", "Other")),
    Significant = ifelse(PValue < 0.05, "YES", "NO")
  ) %>%
  arrange(desc(Ribosomal))

#Custom colors for fill and border 
gene_fill = c("RPL" = "#34A5BA", "RPS" = "#FB7C3A", "Other" = "#B1B1B1")
gene_border = c("RPL" = "#1e9bb3", "RPS" = "#fb6e25", "Other" = "darkgray")

#Volcano Plot
ggplot() +
  # 1. Significant background points
  geom_point(
    data  = LOX_OHT_vs_LOX_CTRL_DE %>% filter(Significant == "YES"),
    aes(x = logFC, y = -log10(PValue)),
    color = "#BFBFBF", size = 0.75
  ) +
  
  # 2. Non-significant background points
  geom_point(
    data  = LOX_OHT_vs_LOX_CTRL_DE %>% filter(Significant == "NO"),
    aes(x = logFC, y = -log10(PValue)),
    color = "lightgrey", size = 0.75
  ) +
  
  # 3. General ribosomal genes 
  geom_point(
    data   = LOX_OHT_vs_LOX_CTRL_DE %>% filter(Ribosomal != "Other" & mgi_symbol != "Rpl11"),
    aes(x = logFC, y = -log10(PValue), fill = Ribosomal, color = Ribosomal),
    shape  = 21,
    stroke = 0.6,
    size   = 2
  ) +
  
  # 4. Highlight specific Rpl11 point 
  geom_point(
    data   = LOX_OHT_vs_LOX_CTRL_DE %>% filter(mgi_symbol == "Rpl11"),
    aes(x = logFC, y = -log10(PValue), fill = Ribosomal),
    color  = "black", 
    shape  = 21,
    stroke = 1.2,     
    size   = 2.5      
  ) +
  
  # 5. Label for Rpl11
  geom_text_repel(
    data   = LOX_OHT_vs_LOX_CTRL_DE %>% filter(mgi_symbol == "Rpl11"),
    aes(x = logFC, y = -log10(PValue), label = mgi_symbol),
    fontface = "bold",
    size = 5,
    box.padding = 0.5,
    point.padding = 0.3,
    min.segment.length = 0,
    segment.color = "black"
  ) +
  
  #Fill scale 
  scale_fill_manual(
    values = gene_fill,
    name   = "Gene Type"
  ) +
  
  #Border scale 
  scale_color_manual(
    values = gene_border,
    guide  = "none" 
  ) +
  
  #Axes limits and breaks
  scale_y_continuous(
    breaks = seq(0, max(-log10(LOX_OHT_vs_LOX_CTRL_DE$PValue), na.rm = TRUE), by = 2.5)
  ) +
  scale_x_continuous(
    limits = c(-3, 3),
    breaks = seq(-3, 3, by = 1)
  ) +
  
  #Labels and themes
  labs(
    x     = "log2FoldChange",
    y     = "-log10(pvalue)",
    title = "LOX-OHT vs LOX-CT"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line   = element_line(color = "grey"),
    legend.text = element_text(size = 20),
    legend.title = element_text(size = 20)
  ) +
  
  #Threshold lines
  geom_vline(xintercept = 0, color = "gray", linewidth = 0.5) +
  geom_hline(yintercept = pvalue_threshold, linetype = "dashed", color = "gray", linewidth = 0.5)



# ==============================================================================
# 1. LOAD TARGET PATHWAYS (GO:BP for Mus musculus)
# ==============================================================================

m_df_c5_BP = msigdbr(species = "Mus musculus", category = "C5", subcategory = "GO:BP")
C5_BP = m_df_c5_BP %>% split(x = .$gene_symbol, f = .$gs_name)

#Create the pathway list containing only GO:BP
list_fgesea_pathways = list(C5_BP)
names(list_fgesea_pathways) = c("C5_BP")

#Initialize output list
limma_pathways_list_LOX_OHT_vs_LOX = list("C5_BP" = list())

# ==============================================================================
# 2. RUN FAST GSEA
# ==============================================================================

for (n in 1:length(list_fgesea_pathways)) {
  gene_sets = list_fgesea_pathways[[n]]
  nPermSimple = 10000
  
  #Prepare logFC vector
  original_gene_list = LOX_OHT_vs_LOX_CTRL_DE$logFC
  names(original_gene_list) = rownames(LOX_OHT_vs_LOX_CTRL_DE)
  
  # Clean and sort
  gene_list = na.omit(original_gene_list)
  gene_list = sort(gene_list, decreasing = TRUE)
  
  #Run fgsea
  fgseaRes = fgsea(
    pathways = gene_sets, 
    stats = gene_list,  
    minSize = 10, 
    maxSize = 1600, 
    nPermSimple = nPermSimple, 
    eps = 0
  )
  
  #Tidy results and assign to output list
  fgseaResTidy = fgseaRes %>% as_tibble() %>% arrange(desc(NES))
  limma_pathways_list_LOX_OHT_vs_LOX[[n]] = fgseaResTidy
}


#Access the results for GO:BP
gobp_results = limma_pathways_list_LOX_OHT_vs_LOX[["C5_BP"]]


# ==============================================================================
# 3. TOP 10 POSITIVE NES BAR PLOT
# ==============================================================================

#Filter top 10 positive pathways and clean their names
top10_gobp_pos = gobp_results %>%
  filter(NES > 0) %>%
  arrange(desc(NES)) %>%
  slice_head(n = 10) %>%
  mutate(
    # Remove "GOBP_" prefix
    clean_pathway = str_remove(pathway, "^GOBP_"),
    # Replace underscores with spaces
    clean_pathway = str_replace_all(clean_pathway, "_", " "),
    # Convert to sentence case (first letter capitalized, rest lowercase)
    clean_pathway = str_to_sentence(clean_pathway)
  )

#BarPlot
p_gsea_bar = ggplot(top10_gobp_pos, aes(x = reorder(clean_pathway, NES), y = NES)) +
  
  geom_col(fill = "#6BAED6", color = "black", linewidth = 0.5, width = 0.7) +
  
  coord_flip() +
  
  #Labels
  labs(
    title = "GO:BP",
    x = NULL, 
    y = "NES"
  ) +
  
  #Theme
  theme_classic(base_size = 15) +
  theme(
    plot.title    = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(face = "bold", size = 12, hjust = 0.5, color = "grey40"),
    axis.text.y   = element_text(face = "bold", color = "black", size = 12),
    axis.text.x   = element_text(color = "black", size = 12),
    axis.title.x  = element_text(face = "bold", margin = margin(t = 12)),
    plot.margin   = margin(20, 20, 20, 20)
  )

print(p_gsea_bar)
