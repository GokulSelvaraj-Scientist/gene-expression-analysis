# Gene Expression Analysis: Dexamethasone Treatment in Airway Smooth Muscle Cells

## Overview
This project performs differential gene expression analysis on a publicly available RNA-seq dataset using R and DESeq2. The dataset examines the transcriptional response of airway smooth muscle cells to dexamethasone — a glucocorticoid widely used to treat asthma and inflammatory airway disease.

## Why This Matters
Glucocorticoids like dexamethasone are among the most prescribed drugs in respiratory medicine, yet the precise molecular mechanisms underlying their anti-inflammatory effects remain incompletely understood. Identifying which genes are up or downregulated in response to treatment provides critical insights for:

- **Drug mechanism of action** — understanding how glucocorticoids suppress airway inflammation at the transcriptional level
- **Biomarker discovery** — differentially expressed genes are candidates for predicting treatment response in clinical trials
- **Target identification** — genes consistently upregulated or downregulated across cell types may represent novel therapeutic targets for steroid-resistant asthma
- **Translational research** — connecting in vitro transcriptomic signatures to clinical outcomes in asthma patients

In a drug development context, this type of analysis is routinely used in early-stage discovery to characterize compound pharmacodynamics and select candidate biomarkers for Phase II/III clinical trials.

## Dataset
- **Source:** `airway` Bioconductor package (publicly available)
- **Type:** RNA-seq count data
- **Samples:** 8 samples across 4 cell lines, treated vs untreated
- **Reference:** Himes et al. (2014) PLoS ONE

## Methods
- Low-count gene filtering (minimum 10 counts across samples)
- Differential expression analysis using **DESeq2**
- Significance thresholds: adjusted p-value < 0.05, |log2 fold change| > 1
- Variance stabilizing transformation (VST) for visualization

## Outputs
| File | Description |
|---|---|
| `volcano_plot.png` | Volcano plot showing DE genes with top hits labeled |
| `heatmap_top30_genes.png` | Heatmap of top 30 differentially expressed genes |
| `ma_plot.png` | MA plot showing fold change vs mean expression |
| `differential_expression_results.csv` | Full results table with all statistics |

## Key Findings
- Identified significantly upregulated and downregulated genes in response to dexamethasone
- Top upregulated genes include known glucocorticoid response elements consistent with published literature
- Results are consistent with known glucocorticoid receptor signaling pathway activation
- The heatmap reveals clear sample clustering by treatment status, confirming strong transcriptional response

## Biological Interpretation
The volcano plot reveals a striking asymmetry — more genes are upregulated than downregulated — consistent with glucocorticoids acting primarily as transcriptional activators of anti-inflammatory genes rather than repressors. The MA plot confirms that differentially expressed genes span the full range of expression levels, suggesting both highly expressed structural genes and lowly expressed signaling molecules are affected by treatment. Cell size and shape uniformity of the heatmap clustering confirms that treatment effect dominates over cell line variation, which is a positive indicator for the generalizability of findings across patients.

## How to Run
1. Install R and RStudio
2. Install required packages:
```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("DESeq2", "airway"))
install.packages(c("ggplot2", "dplyr", "pheatmap", "RColorBrewer", "ggrepel"))
```
3. Run `gene_expression_analysis.R` in RStudio

## Requirements
- R >= 4.0
- DESeq2, airway, ggplot2, dplyr, pheatmap, RColorBrewer, ggrepel

## Author
**Gokul Selvaraj, PhD**
GitHub: [GokulSelvaraj-Scientist](https://github.com/GokulSelvaraj-Scientist)
