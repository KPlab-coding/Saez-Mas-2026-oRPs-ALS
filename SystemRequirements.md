## System requirements and installation

### Hardware requirements
These pipelines require a standard computer with enough RAM to support the in-memory operations associated with bulk RNA-seq data analysis. 

**Tested environment:** The pipeline and scripts have been successfully built and tested on a CentOS Linux server equipped with an Intel(R) Xeon(R) W-2295 CPU @ 3.00GHz (36 cores) and 503 GiB of RAM.

### Software Requirements
The analysis was developed entirely in R. While R is cross-platform and the scripts should run on macOS, Windows, or Linux, this specific pipeline has been tested on the following environment:

**Operating system:** CentOS Linux

**Programming language:** R version 4.4.0 

**R package dependencies:**
The main packages utilized include:

* **Data manipulation:** `tidyverse` (2.0.0), `dplyr` (1.1.4), `tibble` (3.2.1), `stringr` (1.5.1), `readxl` (1.4.5), `readr` (2.1.5), `openxlsx` (4.2.8), `writexl` (1.5.3)
* **Transcriptomics and pathway analysis:** `edgeR` (4.4.2), `limma` (3.62.2), `GSVA` (2.0.7), `fgsea` (1.32.4), `msigdbr` (10.0.1), `variancePartition` (1.36.3), `BiocParallel` (1.40.1)
* **Visualization:** `ggplot2` (4.0.0), `patchwork` (1.3.2), `ggpubr` (0.6.0), `ggbiplot` (0.6.2), `ggsignif` (0.6.4), `pheatmap` (1.0.12), `corrplot` (0.95), `vcd` (1.4-13)
* **Machine learning & statistics:** `Boruta` (8.0.0), `survival` (3.5-8), `survminer` (0.5.0), `pROC` (1.19.0.1)
* **Reporting:** `rmarkdown` (2.29), `knitr` (1.50), `kableExtra` (1.4.0.19)

### Installation Guide
To run these pipeline, ensure you have R version 4.4.0 installed. You can install the required packages using standard CRAN and Bioconductor commands.

