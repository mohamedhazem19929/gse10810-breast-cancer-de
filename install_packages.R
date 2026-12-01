if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("GEOquery", "limma", "clusterProfiler", "org.Hs.eg.db"), ask = FALSE, update = FALSE)
install.packages(c("ggplot2", "ggrepel", "pheatmap"))
