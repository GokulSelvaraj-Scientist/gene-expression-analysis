# ============================================================
# Gene Expression Analysis: Airway Smooth Muscle Dataset
# Author: Gokul Selvaraj
# GitHub: GokulSelvaraj-Scientist
# Description: Differential gene expression analysis using
#              DESeq2 on a publicly available RNA-seq dataset
# ============================================================

# --- Load Libraries ---
library(DESeq2)
library(ggplot2)
library(dplyr)
library(pheatmap)
library(RColorBrewer)
library(ggrepel)

# --- Install if needed ---
# if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install(c("DESeq2", "airway"))
# install.packages(c("ggplot2", "dplyr", "pheatmap", "RColorBrewer", "ggrepel"))

# --- Load Public Dataset ---
library(airway)
data("airway")

# The airway dataset contains RNA-seq data from airway smooth muscle cells
# treated with dexamethasone (a glucocorticoid) vs untreated controls
dds <- DESeqDataSet(airway, design = ~ cell + dex)

# --- Pre-filtering: remove low count genes ---
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]

cat("Number of genes after filtering:", nrow(dds), "\n")

# --- Run DESeq2 ---
dds <- DESeq(dds)
res <- results(dds, contrast = c("dex", "trt", "untrt"))
res <- res[order(res$padj), ]

cat("\nSummary of differential expression results:\n")
summary(res)

# --- Convert to dataframe for plotting ---
res_df <- as.data.frame(res) %>%
  tibble::rownames_to_column("gene") %>%
  filter(!is.na(padj)) %>%
  mutate(
    significance = case_when(
      padj < 0.05 & log2FoldChange > 1  ~ "Upregulated",
      padj < 0.05 & log2FoldChange < -1 ~ "Downregulated",
      TRUE ~ "Not significant"
    )
  )

# --- Plot 1: Volcano Plot ---
top_genes <- res_df %>%
  filter(significance != "Not significant") %>%
  arrange(padj) %>%
  head(15)

volcano_plot <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj), color = significance)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c(
    "Upregulated"     = "#E63946",
    "Downregulated"   = "#457B9D",
    "Not significant" = "#AAAAAA"
  )) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black", alpha = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black", alpha = 0.5) +
  geom_text_repel(
    data = top_genes,
    aes(label = gene),
    size = 3,
    max.overlaps = 15,
    color = "black"
  ) +
  labs(
    title    = "Volcano Plot: Dexamethasone Treatment vs Untreated",
    subtitle = "Airway Smooth Muscle Cells (RNA-seq)",
    x        = "Log2 Fold Change",
    y        = "-Log10 Adjusted P-value",
    color    = "Expression Status",
    caption  = "Thresholds: |log2FC| > 1, padj < 0.05"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title    = element_text(face = "bold"),
    legend.position = "top"
  )

ggsave("volcano_plot.png", volcano_plot, width = 9, height = 7, dpi = 300)
cat("Saved: volcano_plot.png\n")

# --- Plot 2: Heatmap of Top 30 DE Genes ---
top30_genes <- res_df %>%
  filter(significance != "Not significant") %>%
  arrange(padj) %>%
  head(30) %>%
  pull(gene)

vsd <- vst(dds, blind = FALSE)
mat <- assay(vsd)[top30_genes, ]
mat <- mat - rowMeans(mat)

annotation_col <- as.data.frame(colData(vsd)[, c("cell", "dex")])

png("heatmap_top30_genes.png", width = 900, height = 1000, res = 150)
pheatmap(
  mat,
  annotation_col  = annotation_col,
  cluster_rows    = TRUE,
  cluster_cols    = TRUE,
  show_rownames   = TRUE,
  show_colnames   = FALSE,
  color           = colorRampPalette(rev(brewer.pal(9, "RdBu")))(100),
  main            = "Heatmap: Top 30 Differentially Expressed Genes\nDexamethasone vs Untreated"
)
dev.off()
cat("Saved: heatmap_top30_genes.png\n")

# --- Plot 3: MA Plot ---
ma_df <- res_df %>%
  mutate(baseMean_log = log10(baseMean + 1))

ma_plot <- ggplot(ma_df, aes(x = baseMean_log, y = log2FoldChange, color = significance)) +
  geom_point(alpha = 0.5, size = 1.2) +
  scale_color_manual(values = c(
    "Upregulated"     = "#E63946",
    "Downregulated"   = "#457B9D",
    "Not significant" = "#AAAAAA"
  )) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  labs(
    title    = "MA Plot: Dexamethasone Treatment vs Untreated",
    subtitle = "Airway Smooth Muscle Cells",
    x        = "Log10 Mean Normalized Count",
    y        = "Log2 Fold Change",
    color    = "Expression Status"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title    = element_text(face = "bold"),
    legend.position = "top"
  )

ggsave("ma_plot.png", ma_plot, width = 9, height = 6, dpi = 300)
cat("Saved: ma_plot.png\n")

# --- Save Results Table ---
write.csv(res_df, "differential_expression_results.csv", row.names = FALSE)
cat("Saved: differential_expression_results.csv\n")

cat("\nAnalysis complete. All outputs saved.\n")
