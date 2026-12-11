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
├── Proteomics data/
│   └── ALS_mutated_U2OS/
│       ├── Proteomics_U2OS_ALS_Muts.html
│       ├── Proteomics_U2OS_ALS_Muts.Rmd
│       └── Proteomics_U2OS_ALS_Muts.R
└── RNA-Seq data/
    ├── Cell lines/
    │   ├── BMAA Toxin/
    │   │   ├── BMAA_GSEA.html
    │   │   ├── BMAA_GSEA.Rmd
    │   │   └── BMAA_GSEA.R
    │   └── MEFs Rpl11/
    │       ├── MEFs.html
    │       ├── MEFs.Rmd
    │       └── MEFs.R
    └── Human data/
        ├── ALS/
        │   └── RP Signature ALS/
        │       ├── RibosomalSign_GSEA_CervicalCerebellum.html
        │       ├── RibosomalSign_GSEA_CervicalCerebellum.Rmd
        │       └── RibosomalSign_GSEA_CervicalCerebellum.R
        └── Ribosomopathy/
            ├── DBA_Volcano_Script.html
            ├── DBA_Volcano_Script.Rmd
            └── DBA_Volcano_Script.R
```
<br>

## 📦 System requirements

The required R packages and dependencies are listed in: [SystemRequirements.md](https://github.com/KPlab-coding/Saez-Mas-2026-oRPs-ALS/blob/main/SystemRequirements.md)

<br>

## 📊 RNA-Seq data

### 🧫 Cell models

| Cell model | Experimental condition | Code link |
|:---|:---|:---:|
| **Human U2OS** | BMAA-treated | [View Analysis](https://kplab-coding.github.io/Saez-Mas-2026-oRPs-ALS/RNA-Seq%20data/Cell%20lines/BMAA%20Toxin/BMAA_GSEA.html) |
| **Mouse MEFs** | Rpl11<sup>lox/lox</sup> | [View Analysis](https://kplab-coding.github.io/Saez-Mas-2026-oRPs-ALS/RNA-Seq%20data/Cell%20lines/MEFs%20Rpl11/MEFs.html) |

<br>

### 👩‍🦱👨‍🦱 Human data

**Amyotrophic Lateral Sclerosis (ALS)**

<table style="width: 100%; margin-bottom: 20px;">
  <thead>
    <tr>
      <th>Dataset</th>
      <th>Analysis focus</th>
      <th style="text-align:center;">Code Link</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td rowspan="3" style="vertical-align:middle;"><strong>NYGC ALS Consortium</strong></td>
      <td>1. Covariable selection</td>
      <td style="text-align:center;"><a href="https://kplab-coding.github.io/Saez-Mas-2026-oRPs-ALS/RNA-Seq%20data/Human%20data/ALS/NYGC%20Covariable%20analysis/CovariableSelection_NYGC.html">View Analysis</a></td>
    </tr>
    <tr>
      <td>2. Ribosome biogenesis analysis</td>
      <td style="text-align:center;"><a href="https://kplab-coding.github.io/Saez-Mas-2026-oRPs-ALS/RNA-Seq%20data/Human%20data/ALS/RP%20Signature%20ALS/RibosomalSign_GSEA_CervicalCerebellum.html">View Analysis</a></td>
    </tr>
    <tr>
      <td>3. ALS transcriptomic signature</td>
      <td style="text-align:center;"><a href="https://kplab-coding.github.io/Saez-Mas-2026-oRPs-ALS/RNA-Seq%20data/Human%20data/ALS/ALS%20Signature/ALS_Signature.html">View Analysis</a></td>
    </tr>
  </tbody>
</table>

<br>

**Ribosomopathy**
| Dataset | Code link |
|-------------------|----------------|
|  **Diamond-Blackfan Anemia (DBA)** | [View Analysis](https://kplab-coding.github.io/Saez-Mas-2026-oRPs-ALS/RNA-Seq%20data/Human%20data/Ribosomopathy/DBA_Volcano_Script.html) |

<br>

---

## ⚗️ Proteomics data

### 🧫 Cell lines

<table>
  <thead>
    <tr>
      <th>Cell model</th>
      <th>Analysis focus</th>
      <th>Code link</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td><strong>TDP43 mutation</strong> (U2OS)</td>
      <td rowspan="3" style="text-align:center; vertical-align:middle;">
        Pathways from ALS-related mutations
      </td>
      <td rowspan="3" style="text-align:center; vertical-align:middle;">
        <a href="https://kplab-coding.github.io/Saez-Mas-2026-oRPs-ALS/Proteomics%20data/ALS_mutated_U2OS/Proteomics_U2OS_ALS_Muts.html">View Analysis</a>
      </td>
    </tr>
    <tr>
      <td><strong>hnRNPA2 mutation</strong> (U2OS)</td>
    </tr>
    <tr>
      <td><strong>(PR)<sub>97</sub> mutation</strong> (U2OS)</td>
    </tr>
  </tbody>
</table>

---
<br>

## 📧 Contact and support

The code in this repository was developed by Guillermo de la Vega Barranco.

For reproducibility issues, please contact the corresponding authors of the manuscript.

