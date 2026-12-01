# Differential Gene Expression in Breast Cancer (GSE10810)

Reproducible analysis of public microarray data comparing **breast tumor** and **normal breast tissue**
to identify differentially expressed genes (DEGs) and enriched biological processes.

## Data
- GEO accession: [GSE10810](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE10810)
- Platform: Affymetrix Human Genome U133 Plus 2.0 Array (GPL570)
- Samples: 31 breast tumors, 27 normal controls (some samples are paired)
- Original study: Pedraza et al., *Cancer* 2010

## Methods
1. Download data with **GEOquery** (cached locally after the first run); log2-transform if required.
2. Quality control with PCA.
3. Differential expression with **limma** (linear model + empirical Bayes), Benjamini-Hochberg correction.
4. DEG cutoffs: adjusted P < 0.05 and |log2FC| > 1.
5. Visualization: volcano plot, heatmap of top 50 genes.
6. GO Biological Process enrichment: hypergeometric test over GO annotations from **org.Hs.eg.db**
   (GOALL, ancestors included; set size 10-500; BH correction), the same statistic used by
   clusterProfiler::enrichGO, implemented to run in low-memory environments.

## How to run
```r
source("install_packages.R")   # once
source("analysis.R")           # run the full analysis
```
Outputs are written to `results/`. The first run downloads the dataset from GEO and saves
`gse10810.rds` so later runs skip the download.

## Results
- PCA separates tumor from normal samples along PC1 (20.6% of variance): `results/pca.png`.
- **1,632 differentially expressed genes** (529 up, 1,103 down in tumor vs normal) at
  adj. P < 0.05 and |log2FC| > 1: `results/DEGs_adjP0.05_logFC1.csv`
  (full per-probe table in `results/all_probes_limma.csv`).
- Top up-regulated in tumor: **COL10A1** (log2FC 4.8), **KIAA0101** (3.7), **INHBA** (3.5),
  **CKS2** (3.0), **ZWINT** (2.6) — cell-cycle and extracellular-matrix genes, plus ERBB2
  (log2FC 1.2, adj. P = 5.3e-05).
- Top down-regulated in tumor: **SCARA5** (log2FC -4.4), **FIGF** (-4.1), **ATP1A2** (-3.6),
  **CA4** (-3.5), **ADH1C** (-3.0), **ABCA6** (-2.7).
- Volcano plot: `results/volcano.png`; heatmap of top 50 DEGs: `results/heatmap_top50.png`.
- **1,208 enriched GO Biological Process terms** (adj. P <= 0.05):
  `results/GO_BP_enrichment.csv`, dotplot of the top 15 in `results/GO_BP_dotplot.png`.
  Strongest signals: circulatory system process and blood circulation, regulation of
  angiogenesis/vasculature development, epithelial cell differentiation and proliferation,
  cell motility/migration, and extracellular matrix organization.
- Exact package versions: `results/sessionInfo.txt`.

## Limitations
- Pairing between some tumor/normal samples is not modeled.
- Probe-to-gene collapsing keeps the most significant probe per gene.
- Microarray data from a single cohort; findings are not externally validated.

## Tools
R, GEOquery, limma, ggplot2, ggrepel, pheatmap, clusterProfiler, org.Hs.eg.db, GO.db
