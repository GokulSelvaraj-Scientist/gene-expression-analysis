# Gene Expression Analysis: Breast Cancer Tumor vs Normal

## Overview
Differential gene expression analysis comparing breast cancer tumor tissue versus normal tissue using simulated GEO-style RNA-seq data (based on GSE45827 dataset structure).

## Biological Question
Which genes are significantly up or downregulated in breast cancer tumor tissue compared to normal tissue?

## Methods
- Simulated expression matrix (500 genes, 30 samples) modeled on real GEO data structure
- Fold change calculation between tumor (n=15) and normal (n=15) samples
- Benjamini-Hochberg correction for multiple testing
- Significance threshold: adjusted p-value < 0.05 and |log2FC| > 1

## Results
- 25 genes significantly upregulated in tumor tissue
- 25 genes significantly downregulated in tumor tissue
- Visualized via volcano plot, heatmap, and summary barplot

## Outputs
| File | Description |
|---|---|
| `volcano_plot.png` | Volcano plot of all 500 genes colored by significance |
| `heatmap_top_genes.png` | Heatmap of top 40 DE genes across all samples |
| `de_summary_barplot.png` | Summary of up vs downregulated gene counts |

## How to Run
```r
# Install required packages if needed
install.packages(c("tidyverse", "ggrepel", "pheatmap", "RColorBrewer"))

# Run analysis
source("analysis.R")
```

## Skills Demonstrated
- R / ggplot2 / tidyverse
- RNA-seq data structure and interpretation
- Statistical testing and multiple comparison correction
- Scientific data visualization
- Biological interpretation of expression data

## Dataset
Simulated data modeled on: GSE45827 (Breast cancer gene expression profiling)
Real data available at: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE45827
