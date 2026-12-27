#R Packages
library(Seurat)
library(dplyr)
library(tibble)
library(stringr)
library(ggplot2)
library(patchwork)
library(readxl)
library(writexl)
library(DESeq2)
library(msigdbr)
library(fgsea)

gitler_dir = "path_to_input"
jensen_dir = "path_to_input"
main_dir   = "path_to_input"
output_dir = "path_to_output"

#Load alpha motor neurons (Seurat object from GSE306676)
obj = readRDS(paste0(gitler_dir, "GSE306676_alpha_label_transfer_50.rds"))

#Disease stage order
obj$stage = factor(obj$stage, levels = c("ctl", "sod.early", "sod.mid", "sod.end"))

#Cluster 2 = disease-associated motor neurons (DMs)
DM_LABEL    = "Disease-associated motor neurons (DMs)"
OTHER_LABEL = "Other alpha motor neurons"
obj$cluster_DM_vs_other = factor(ifelse(obj$seurat_clusters == "2", DM_LABEL, OTHER_LABEL),
                                 levels = c(DM_LABEL, OTHER_LABEL))

#snRNA-seq libraries and nuclei per stage
rbind(`snRNA-seq libraries` = tapply(obj$orig.ident, obj$stage, n_distinct),
print(as.data.frame.matrix(table(obj$cluster_DM_vs_other, obj$stage))))


# Signature scores

#Ribosomal gene sets (mouse), only genes present in the RNA assay
RPS_genes = c("Rps7","Rps11","Rps4x","Rps9","Rps19","Rps3a","Rps15a","Rps25","Rps3","Rps8",
              "Rps18","Rps5","Rps24","Rps17","Rps29","Rps27","Rps10","Rps16","Rps23","Rps13",
              "Rps20","Rps6","Rps15","Rpsa","Rps27l","Rps28","Rps12","Rps2","Rps21","Rps14",
              "Rps26","Rps27a")
RPL_genes = c("Rpl39","Rpl17","Rpl13","Rpl26","Rpl3","Rpl10a","Rpl18","Rpl27","Rpl7a","Rpl13a",
              "Rpl7","Rpl6","Rpl35","Rpl4","Rpl12","Rpl8","Rpl30","Rpl15","Rpl34","Rpl18a",
              "Rpl29","Rpl32","Rpl14","Rpl19","Rpl21","Rpl27a","Rpl11","Rpl38","Rpl22","Rpl10",
              "Rpl28","Rpl36","Rpl5","Rplp0","Rpl23a","Rpl9","Rpl24","Rplp2","Rplp1","Rpl23",
              "Rpl31","Rpl35a","Rpl37a","Rpl36a")
RP_genes = intersect(c(RPS_genes, RPL_genes), rownames(obj[["RNA"]]))

#mTORC1 signaling (MSigDB Hallmark, mouse)
HALLMARK_MTORC1_SIGNALING_MOUSE = c(
  "Abcf2", "Acaca", "Acly", "Acsl3", "Actr2", "Actr3", "Add3", "Adipor2",
  "Ak4", "Aldoa", "Arpc5l", "Asns", "Atp2a2", "Atp5mc1", "Atp6v1d",
  "Aurka", "Bcat1", "Bhlhe40", "Btg2", "Bub1", "Cacybp", "Calr", "Canx",
  "Ccnf", "Ccng1", "Cct6a", "Cd9", "Cdc25a", "Cdkn1a", "Cfp", "Cops5",
  "Coro1a", "Cth", "Ctsc", "Cxcr4", "Cyb5b", "Cyp51", "Dapp1", "Ddit3",
  "Ddit4", "Ddx39a", "Dhcr24", "Dhcr7", "Dhfr", "Ebp", "Edem1", "Eef1e1",
  "Egln3", "Eif2s2", "Elovl5", "Elovl6", "Eno1b", "Eprs1", "Ero1a",
  "Etf1", "Fads1", "Fads2", "Fdxr", "Fgl2", "Fkbp2", "G6pdx", "Gapdh-ps15",
  "Gbe1", "Gclc", "Gga2", "Gla", "Glrx", "Gmps", "Got1", "Gpi1", "Gsk3b",
  "Gsr", "Gtf2h1", "Hk2", "Hmbs", "Hmgcr", "Hmgcs1", "Hprt1", "Hsp90b1",
  "Hspa4", "Hspa5", "Hspa9", "Hspd1", "Hspe1", "Idh1", "Idi1", "Ifi30",
  "Ifrd1", "Igfbp5", "Immt", "Insig1", "Itgb2", "Ldha", "Ldlr", "Lgmn",
  "Lta4h", "M6pr", "Map2k3", "Mcm2", "Mcm4", "Me1", "Mllt11", "Mthfd2",
  "Mthfd2l", "Nampt", "Nfil3", "Nfkbib", "Nfyc", "Nherf1", "Niban1",
  "Nmt1", "Nufip1", "Nup205", "Nupr1", "P4ha1", "Pdap1", "Pdk1", "Pfkl",
  "Pgk1", "Pgm1", "Phgdh", "Pik3r3", "Pitpnb", "Plk1", "Plod2", "Pno1",
  "Pnp", "Polr3g", "Ppa1", "Ppia", "Ppp1r15a", "Prdx1", "Psat1", "Psma3",
  "Psma4", "Psmb5", "Psmc2", "Psmc4", "Psmc6", "Psmd12", "Psmd13",
  "Psmd14", "Psme3", "Psmg1", "Psph", "Qdpr", "Rab1a", "Rdh11", "Rit1",
  "Rpa1", "Rpn1", "Rrm2", "Rrp9", "Sc5d", "Sdf2l1", "Sec11a", "Serp1",
  "Serpinh1", "Shmt2", "Skap2", "Sla", "Slc1a4", "Slc1a5", "Slc2a1",
  "Slc2a3", "Slc37a4", "Slc6a6", "Slc7a11", "Slc7a5", "Sord", "Sqle",
  "Sqstm1", "Srd5a1", "Ssr1", "Stard4", "Stc1", "Stip1", "Sytl2", "Tbk1",
  "Tcea1", "Tes", "Tfrc", "Tm7sf2", "Tmem97", "Tomm40", "Tpi1", "Trib3",
  "Tuba4a", "Tubg1", "Txnrd1", "Ube2d3", "Uchl5", "Ufm1", "Ung", "Uso1",
  "Vldlr", "Wars1", "Xbp1", "Ykt6"
)

#Module scores (RNA assay). AddModuleScore adds a "1" to the column name
obj = AddModuleScore(obj, features = list(RP_genes), name = "RP_score", assay = "RNA")
obj = AddModuleScore(obj, features = list(HALLMARK_MTORC1_SIGNALING_MOUSE), name = "HALLMARK_MTORC1_SIGNALING", assay = "RNA")

#Same number of nuclei per stage (the smallest one), only for the UMAPs:
#panels with more cells look more intense. Scores use all cells
set.seed(123)
n_per_stage = min(table(obj$stage))
cells_balanced = unlist(lapply(split(colnames(obj), obj$stage), function(cells) {
  sample(cells, min(length(cells), n_per_stage))
}))
obj_balanced = subset(obj, cells = cells_balanced)


# Disease-associated motor neurons (Figure 5D)

#DMs in mint green, rest of alpha motor neurons in grey
dm_vs_other_cols = setNames(c("#3EB489", "grey85"), c(DM_LABEL, OTHER_LABEL))

#Boxed stage titles
strip_box_theme = theme(strip.background = element_rect(colour = "black", fill = "white", linewidth = rel(2)),
                        strip.text = element_text(face = "plain", size = 12.8, colour = "grey10",
                                                  margin = ggplot2::margin(4.4, 4.4, 4.4, 4.4)))

DimPlot(obj_balanced, group.by = "cluster_DM_vs_other", cols = dm_vs_other_cols,
        split.by = "stage", order = DM_LABEL) + ggtitle(NULL) + strip_box_theme +
  theme(legend.position = "bottom")


# Signature scores per stage (Figure 5E–F)

#Violin plot of a score per stage (all nuclei), with median boxplot and n per stage.
#Each SOD1 stage vs ctl: Wilcoxon rank-sum test, Bonferroni correction
STAGE_COLORS = c(ctl = "#4C9BE8", sod.early = "#F4A582", sod.mid = "#E8584C", sod.end = "#B2182B")

plot_score_vln_stage = function(obj, score_col, title, y_max = 0.2) {
  df = data.frame(score = obj[[score_col]][, 1],
                  stage = obj[["stage"]][, 1])

  n_lab = table(df$stage)
  x_lab = paste0(names(n_lab), "\n(n = ", n_lab, ")")

  stats = data.frame(stage = c("sod.early", "sod.mid", "sod.end"))
  stats$p = sapply(stats$stage, function(s) wilcox.test(df$score[df$stage == s], df$score[df$stage == "ctl"])$p.value)
  stats$p.adj = p.adjust(stats$p, method = "bonferroni")
  stats$label = as.character(cut(stats$p.adj, c(-Inf, 1e-4, 1e-3, 1e-2, 0.05, Inf),
                                 labels = c("****", "***", "**", "*", "ns")))
  stats$x_end = match(stats$stage, levels(df$stage))
  y_min = min(df$score)
  stats$y = y_max + 0.07 * (y_max - y_min) * seq_len(nrow(stats))   #brackets above the y axis limit

  ggplot(df, aes(stage, score, fill = stage)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
    geom_violin(scale = "width", color = NA, alpha = 0.85) +
    geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", linewidth = 0.4) +
    geom_segment(data = stats, aes(x = 1, xend = x_end, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.4) +
    geom_text(data = stats, aes(x = (1 + x_end) / 2, y = y, label = label), inherit.aes = FALSE, vjust = -0.3, size = 5) +
    scale_fill_manual(values = STAGE_COLORS) +
    scale_x_discrete(labels = x_lab) +
    coord_cartesian(ylim = c(y_min, y_max), clip = "off") +
    labs(title = title, x = NULL, y = "Module score") +
    theme_classic(base_size = 16) +
    theme(legend.position = "none",
          plot.title  = element_text(margin = margin(b = 75)),
          axis.text.x = element_text(color = "black"),
          axis.text.y = element_text(color = "black"))
}

plot_score_vln_stage(obj, "RP_score1", "RPs") | plot_score_vln_stage(obj, "HALLMARK_MTORC1_SIGNALING1", "MTOR Pathway")

#Scores per nucleus for GraphPad: "long" sheet (one row per nucleus) and one column per stage
to_graphpad = function(values, groups) {
  by_group = split(values, groups)
  n_max = max(lengths(by_group))
  as.data.frame(lapply(by_group, function(x) c(x, rep(NA, n_max - length(x)))), check.names = FALSE)
}

export_scores = function(obj, file) {
  scores = data.frame(Stage = obj$stage, RP_score = obj$RP_score1, MTOR_score = obj$HALLMARK_MTORC1_SIGNALING1)
  write_xlsx(list(long          = scores,
                  RP_GraphPad   = to_graphpad(scores$RP_score,   scores$Stage),
                  MTOR_GraphPad = to_graphpad(scores$MTOR_score, scores$Stage)),
             paste0(output_dir, file))
}

export_scores(obj,          "Scores_RP_MTOR_by_stage.xlsx")
export_scores(obj_balanced, "Scores_RP_MTOR_by_stage_RandomSubset.xlsx")


# Signature scores on the UMAP (Figure 5G–H)

#UMAP colored by score, split by stage. Diverging scale centered at 0, symmetric and
#limited to the 1st-99th percentile; cells ordered by score (high values on top).
#Narrow panels (aspect ratio 1.3) so the clusters are easier to see
plot_score_umap_stage = function(obj, score_col, title) {
  emb = as.data.frame(Embeddings(obj, "umap"))
  colnames(emb) = c("UMAP_1", "UMAP_2")
  emb$score = obj[[score_col]][rownames(emb), 1]
  emb$stage = obj[["stage"]][rownames(emb), 1]

  emb = arrange(emb, score)
  lim = max(abs(quantile(emb$score, c(0.01, 0.99))))

  ggplot(emb, aes(UMAP_1, UMAP_2, color = score)) +
    geom_point(size = 0.6) +
    scale_color_gradient2(low = "#2c7bb6", mid = "white", high = "#d7191c",
                          midpoint = 0, limits = c(-lim, lim), oob = scales::squish) +
    facet_wrap(~stage, nrow = 1) +
    theme_classic(base_size = 16) + ggtitle(title) +
    theme(aspect.ratio = 1.3)
}

plot_score_umap_stage(obj_balanced, "RP_score1", "RPs")
plot_score_umap_stage(obj_balanced, "HALLMARK_MTORC1_SIGNALING1", "MTOR Pathway")


# DMs vs other alpha motor neurons (Figure 5I–J)


## DE Analysis

#Pseudobulk: cluster 2 (DMs) vs rest of alpha motor neurons
obj$cluster2 = factor(ifelse(obj$seurat_clusters == "2", "C2", "Rest"), levels = c("Rest", "C2"))

#Keep sample x group combinations with at least 50 nuclei
n_by_sample = table(obj$orig.ident, obj$cluster2)
n_per_nucleus = n_by_sample[cbind(as.character(obj$orig.ident), as.character(obj$cluster2))]
obj_pb = subset(obj, cells = colnames(obj)[n_per_nucleus >= 50])

#Sum raw counts per sample x group
pb = AggregateExpression(obj_pb, assays = "RNA", group.by = c("orig.ident", "cluster2"), return.seurat = FALSE)$RNA

coldata = data.frame(sample = colnames(pb))
coldata$cluster2 = factor(ifelse(grepl("C2$", coldata$sample), "C2", "Rest"), levels = c("Rest", "C2"))
rownames(coldata) = coldata$sample

#DESeq2
dds = DESeqDataSetFromMatrix(countData = round(as.matrix(pb)), colData = coldata, design = ~ cluster2)
dds = DESeq(dds, minReplicatesForReplace = Inf)

res_c2 = results(dds, contrast = c("cluster2", "C2", "Rest")) %>%
  as.data.frame() %>%
  rownames_to_column("gene") %>%
  filter(!is.na(padj)) %>%
  arrange(padj)

write_xlsx(res_c2, paste0(output_dir, "DE_DMs_vs_OtherClusters.xlsx"))


## Pathway Analysis

#MSigDB collections (mouse) + Jensen Diseases
SPECIES = "Mus musculus"

get_sets = function(collection, subcollection = NULL) {
  msigdbr(species = SPECIES, collection = collection, subcollection = subcollection) %>%
    split(x = .$gene_symbol, f = .$gs_name)
}

#Jensen Diseases (human genes -> mouse orthologs)
JENSEN_DISEASES = as.data.frame(read_excel(paste0(jensen_dir, "JENSEN_DISEASES.xlsx")),
                                stringsAsFactors = FALSE, check.names = FALSE)
colnames(JENSEN_DISEASES)[1] = "DISEASE"

JENSEN_list = apply(JENSEN_DISEASES[, -1], 1, function(x) {
  x = x[!is.na(x) & x != ""]
  unique(trimws(x))
})
names(JENSEN_list) = gsub(" ", "_", toupper(JENSEN_DISEASES$DISEASE))

Conversion_Human_Mouse = as.data.frame(read_excel(paste0(main_dir, "Conversion_Human_Mouse.xlsx"))) %>%
  dplyr::select(`Gene name`, `Mouse gene name`) %>%
  filter(!is.na(`Gene name`), `Gene name` != "",
         !is.na(`Mouse gene name`), `Mouse gene name` != "") %>%
  distinct()

convert_human_to_mouse = function(genes) {
  unique(Conversion_Human_Mouse$`Mouse gene name`[Conversion_Human_Mouse$`Gene name` %in% genes])
}
JENSEN_list = lapply(JENSEN_list, convert_human_to_mouse)

list_fgesea_pathways = list(
  hallmarks   = get_sets("H"),
  C2_REACTOME = get_sets("C2", "CP:REACTOME"),
  C2_BIOCARTA = get_sets("C2", "CP:BIOCARTA"),
  C2_KEGG     = get_sets("C2", "CP:KEGG_LEGACY"),
  C2_WIKI     = get_sets("C2", "CP:WIKIPATHWAYS"),
  C5_BP       = get_sets("C5", "GO:BP"),
  C5_CC       = get_sets("C5", "GO:CC"),
  C5_MF       = get_sets("C5", "GO:MF"),
  JENSEN      = JENSEN_list
)

#GSEA on the log2FC ranking (DMs vs rest)
gene_list = setNames(res_c2$log2FoldChange, res_c2$gene)
gene_list = sort(na.omit(gene_list), decreasing = TRUE)

set.seed(123)
pathways_res_c2 = lapply(list_fgesea_pathways, function(gene_sets) {
  fgsea(pathways = gene_sets, stats = gene_list,
        minSize = 10, maxSize = 1600, nPermSimple = 10000, eps = 0) %>%
    as_tibble() %>%
    arrange(desc(NES))
})

write_xlsx(pathways_res_c2, paste0(output_dir, "Pathways_MD_vs_Others.xlsx"))


## Gene Ontology barplots

#Top 10 terms UP in DMs (nominal p-value < 0.05)
sets   = c("C5_BP", "C5_CC")
titles = c(C5_BP = "GO Biological Process", C5_CC = "GO Cellular Component")

for (s in sets) {
  top_up = pathways_res_c2[[s]] %>%
    filter(NES > 0, pval < 0.05) %>%
    arrange(desc(NES)) %>%
    slice_head(n = 10) %>%
    mutate(
      label = gsub("^GOBP_|^GOCC_", "", pathway),
      label = gsub("_", " ", label),
      label = str_to_sentence(label),
      label = str_wrap(label, width = 40),
      label = factor(label, levels = rev(label))
    )

  p = ggplot(top_up, aes(NES, label, fill = -log10(pval))) +
    geom_col(width = 0.75, color = "black", linewidth = 0.25) +
    scale_fill_gradient(low = "#FCBBA1", high = "#A50F15", name = expression(-log[10]~"(p-value)")) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Normalized Enrichment Score (NES)", y = NULL, title = paste0(titles[s], " — UP in Cluster 2")) +
    theme_classic(base_size = 14) +
    theme(
      plot.title        = element_text(face = "bold", hjust = 0.5),
      axis.text.y       = element_text(color = "black", size = 11, lineheight = 0.85, face = "bold"),
      axis.text.x       = element_text(color = "black"),
      axis.line         = element_line(linewidth = 0.4),
      axis.ticks.y      = element_blank(),
      legend.position   = "right",
      legend.key.height = unit(0.8, "cm")
    )
  print(p)
}
