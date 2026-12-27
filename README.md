# The accumulation of orphan ribosomal proteins is a hallmark of ALS
> This repository contains the source code, rendered HTML outputs, and documentation required to reproduce the bioinformatic analyses presented in this study. A fully documented version of the analysis is also available via GitHub Pages. The MEFs Rpl11 analysis is provided as a demo/example workflow.
> 
> **The accumulation of orphan ribosomal proteins is a hallmark of ALS**  
> Anabel Sáez-Mas, Guillermo de la Vega-Barranco, Amin El-Manchoud, Iván Ventoso, Sara Rodrigo, Vanesa Lafarga, Oscar Fernández-Capetillo  
> *bioRxiv* 2026. [![bioRxiv](https://img.shields.io/badge/bioRxiv-2026.05.18.725994-b31b1b?style=flat-square&logo=biorxiv)](https://doi.org/10.64898/2026.05.18.725994)

---
## 🖥️ Code availability

All R code is available in this repository. A fully documented version of the analysis can also be found at:  
[https://kplab-coding.github.io/Saez-Mas-2026-oRPs-ALS/](https://kplab-coding.github.io/Saez-Mas-2026-oRPs-ALS/)

The code associated with this study is archived in Zenodo: [![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.20492383-blue?style=flat-square)](https://zenodo.org/records/20492383)

This project is licensed under the terms of the MIT license.


<br>

## 📂 Data availability

**Datasets generated in this study**

| Data type | Accession |
|---|---|
| Bulk RNA-seq | [GSE327905](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE327905) |
| Proteomics (mass spectrometry) | [PXD071379](https://www.ebi.ac.uk/pride/archive?keyword=PXD071379) |

**Publicly available datasets**

| Data type | Species | Sample | Accession |
|---|---|---|---|
| Bulk RNA-seq | Human | NYGC ALS Consortium | [GSE153960](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153960) |
| Bulk RNA-seq | Human | ALS spinal cord | [GSE287256](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE287256) |
| Bulk RNA-seq | Human | ALS blood | [GSE234297](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE234297) |
| Bulk RNA-seq | Human | DBA lymphoblastoid cell lines | [GSE119954](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE119954) |
| Proteomics | Human | ALS spinal cord | [Feneberg et al., 2025](https://doi.org/10.1186/s40478-025-02084-y) (Supplementary Material 3) |
| Bulk RNA-seq | Mouse | SOD1<sup>G93A</sup> spinal cord | [GSE43879](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE43879) |
| Bulk RNA-seq | Mouse | SOD1<sup>G85R</sup> lumbar spinal cord motor neuron bodies | [GSE38820](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE38820) |
| snRNA-seq | Mouse | SOD1<sup>G93A</sup> spinal cord alpha motor neurons | [GSE306676](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE306676) |
  
<br>

## Repository structure 
```text
docs/
├── index.html
└── Figure5/
    ├── Bulk RNA-Seq (Fig 5B-C)/
    │   ├── SOD1_Bulk_RNAseq.html
    │   ├── SOD1_Bulk_RNAseq.Rmd
    │   └── SOD1_Bulk_RNAseq.R
    └── snRNA-Seq (Fig 5D-J)/
        ├── SOD1_snRNAseq_AlphaMNs.html
        ├── SOD1_snRNAseq_AlphaMNs.Rmd
        └── SOD1_snRNAseq_AlphaMNs.R
```
<br>

## 📦 System requirements

The required R packages and dependencies are listed in: [SystemRequirements.md](https://github.com/KPlab-coding/Saez-Mas-2026-oRPs-ALS/blob/main/SystemRequirements.md)

<br>

## 📊 Analyses by figure

### 🐭 Figure 5 · SOD1 mutant mice

| Panels | Data type | Dataset | Code link |
|:---|:---|:---|:---:|
| **Fig 5B–C** | Bulk RNA-seq | SOD1<sup>G93A</sup> spinal cord (GSE43879) and SOD1<sup>G85R</sup> motor neurons (GSE38820) | [View Analysis](https://kplab-coding.github.io/Saez-Mas-2026-oRPs-ALS/Figure5/Bulk%20RNA-Seq%20%28Fig%205B-C%29/SOD1_Bulk_RNAseq.html) |
| **Fig 5D–J** | snRNA-seq | SOD1<sup>G93A</sup> alpha motor neurons (GSE306676) | [View Analysis](https://kplab-coding.github.io/Saez-Mas-2026-oRPs-ALS/Figure5/snRNA-Seq%20%28Fig%205D-J%29/SOD1_snRNAseq_AlphaMNs.html) |

---
<br>

## 📧 Contact and support

The code in this repository was developed by Guillermo de la Vega Barranco.

For reproducibility issues, please contact the corresponding authors of the manuscript.
