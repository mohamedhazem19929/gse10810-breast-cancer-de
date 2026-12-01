# Differential gene expression in breast tumor vs normal tissue (GEO: GSE10810)
# Platform: Affymetrix Human Genome U133 Plus 2.0 (GPL570); 31 tumor, 27 normal samples
# Pipeline: GEOquery -> QC (PCA) -> limma -> volcano/heatmap -> GO BP enrichment
#
# Note on the GO step: it computes the same statistic as clusterProfiler::enrichGO
# (hypergeometric test over GOALL biological-process annotations from org.Hs.eg.db,
# BH correction, gene-set size 10-500) but reads the annotation SQLite tables
# directly. enrichGO itself needs several GB of RAM to build its GO map; this
# implementation completes in a few hundred MB, so the pipeline runs anywhere.

suppressPackageStartupMessages({
  library(GEOquery); library(limma); library(ggplot2); library(ggrepel)
  library(pheatmap); library(clusterProfiler); library(org.Hs.eg.db)
  library(DBI)
})
dir.create("results", showWarnings = FALSE)
options(timeout = 600)  # GEO downloads can be slow

## 1. Load data -------------------------------------------------------------
# Cached: after the first run the expression set is kept in gse10810.rds so
# re-running does not re-download from GEO.
if (file.exists("gse10810.rds")) {
  gset <- readRDS("gse10810.rds")
} else {
  gset <- getGEO("GSE10810", GSEMatrix = TRUE)[[1]]
  saveRDS(gset, "gse10810.rds")
}
ex <- exprs(gset)
pd <- pData(gset)
fd <- fData(gset)

# Log2-transform if needed (same rule used by GEO2R)
qx <- as.numeric(quantile(ex, c(0, 0.25, 0.5, 0.75, 0.99, 1), na.rm = TRUE))
if ((qx[5] > 100) || (qx[6] - qx[1] > 50 && qx[2] > 0)) {
  ex[ex <= 0] <- NA
  ex <- log2(ex)
}

## 2. Define groups ---------------------------------------------------------
# Tries each metadata column until it finds the expected split
# (27 normal, 31 tumor). Inspect the metadata yourself with: View(pd)
assign_group <- function(txt) {
  txt <- tolower(txt)
  ifelse(grepl("control|normal", txt), "Normal",
         ifelse(grepl("tumor|tumour|cancer|carcinoma", txt), "Tumor", NA))
}
group <- NULL
for (col in colnames(pd)) {
  g <- assign_group(as.character(pd[[col]]))
  if (sum(g == "Normal", na.rm = TRUE) == 27 && sum(g == "Tumor", na.rm = TRUE) == 31) {
    cat("Groups taken from metadata column:", col, "\n")
    group <- g
    break
  }
}
if (is.null(group)) {
  print(head(pd[, c("title", "source_name_ch1")], 60))
  stop("Could not split samples into 27 Normal / 31 Tumor automatically. ",
       "Look at the printed metadata (and View(pd)), then set 'group' by hand.")
}
print(table(group))
group <- factor(group, levels = c("Normal", "Tumor"))
group_colors <- c(Normal = "#F8766D", Tumor = "#00BFC4")  # ggplot2 defaults, used everywhere

## 3. QC: PCA ---------------------------------------------------------------
pca <- prcomp(t(na.omit(ex)), scale. = TRUE)
pv <- round(100 * summary(pca)$importance[2, 1:2], 1)
pca_df <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2], Group = group)
p_pca <- ggplot(pca_df, aes(PC1, PC2, colour = Group)) + geom_point(size = 2.5) +
  scale_colour_manual(values = group_colors) +
  labs(title = "PCA of GSE10810 samples",
       x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)")) +
  theme_bw()
ggsave("results/pca.png", p_pca, width = 6, height = 5, dpi = 300)

## 4. Differential expression with limma ------------------------------------
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)
fit <- lmFit(ex, design)
fit <- contrasts.fit(fit, makeContrasts(Tumor - Normal, levels = design))
fit <- eBayes(fit)
tt <- topTable(fit, number = Inf, adjust.method = "BH")

stopifnot("Gene Symbol" %in% colnames(fd))
tt$Probe  <- rownames(tt)
tt$Symbol <- sub(" ///.*", "", fd[rownames(tt), "Gene Symbol"])
tt <- tt[!is.na(tt$Symbol) & tt$Symbol != "", ]
write.csv(tt, "results/all_probes_limma.csv", row.names = FALSE)

# One probe per gene (keep the most significant)
tt_gene <- tt[!duplicated(tt$Symbol), ]
deg <- subset(tt_gene, adj.P.Val < 0.05 & abs(logFC) > 1)
write.csv(deg, "results/DEGs_adjP0.05_logFC1.csv", row.names = FALSE)
cat("DEGs:", nrow(deg), " (up:", sum(deg$logFC > 0), " down:", sum(deg$logFC < 0), ")\n")

## 5. Volcano plot ----------------------------------------------------------
tt_gene$Status <- "NS"
tt_gene$Status[tt_gene$adj.P.Val < 0.05 & tt_gene$logFC >  1] <- "Up"
tt_gene$Status[tt_gene$adj.P.Val < 0.05 & tt_gene$logFC < -1] <- "Down"
top_lab <- head(tt_gene[order(tt_gene$adj.P.Val), ], 10)
p_vol <- ggplot(tt_gene, aes(logFC, -log10(adj.P.Val), colour = Status)) +
  geom_point(alpha = 0.5, size = 1) +
  scale_colour_manual(values = c(Down = "blue", NS = "grey70", Up = "red")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_text_repel(data = top_lab, aes(label = Symbol), colour = "black",
                  size = 3, max.overlaps = 20, seed = 42) +
  labs(title = "Tumor vs Normal (limma)", x = "log2 fold change", y = "-log10 adjusted P") +
  theme_bw()
ggsave("results/volcano.png", p_vol, width = 7, height = 6, dpi = 300)

## 6. Heatmap of top 50 genes ----------------------------------------------
top50 <- head(tt_gene[order(tt_gene$adj.P.Val), ], 50)
mat <- ex[top50$Probe, ]
rownames(mat) <- top50$Symbol
annot <- data.frame(Group = group, row.names = colnames(mat))
pheatmap(mat, scale = "row", annotation_col = annot, show_colnames = FALSE,
         annotation_colors = list(Group = group_colors),
         fontsize_row = 6, filename = "results/heatmap_top50.png", width = 8, height = 9)

## 7. GO Biological Process enrichment --------------------------------------
# Memory-light equivalent of clusterProfiler::enrichGO(ont = "BP"):
# same GOALL BP annotations, hypergeometric test, BH correction, set size 10-500.
if (nrow(deg) > 0) {
  sig_ids  <- unique(bitr(deg$Symbol,      fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID)
  univ_ids <- unique(bitr(tt_gene$Symbol,  fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID)
  cat("Mapped to Entrez:", length(sig_ids), "DEGs /", length(univ_ids), "background\n")

  sq <- dbConnect(RSQLite::SQLite(), system.file("extdata", "org.Hs.eg.sqlite", package = "org.Hs.eg.db"))
  mp <- dbGetQuery(sq, "SELECT g.gene_id AS gene_id, a.go_id AS go_id
                        FROM go_bp_all a JOIN genes g ON a._id = g._id")
  mp <- mp[mp$gene_id %in% univ_ids, ]
  symtab <- dbGetQuery(sq, "SELECT g.gene_id AS gene_id, i.symbol AS symbol
                            FROM genes g JOIN gene_info i ON g._id = i._id")
  dbDisconnect(sq)

  tsize <- table(mp$go_id)
  mp <- mp[mp$go_id %in% names(tsize)[tsize >= 10 & tsize <= 500], ]
  terms <- split(mp$gene_id, mp$go_id)
  N <- length(univ_ids); K <- length(sig_ids)

  res <- do.call(rbind, lapply(names(terms), function(g) {
    genes <- unique(terms[[g]])
    m <- length(genes); q <- length(intersect(genes, sig_ids))
    if (q == 0) return(NULL)
    data.frame(ID = g, Count = q, termSize = m,
               pvalue = phyper(q - 1, m, N - m, K, lower.tail = FALSE),
               geneID = paste(intersect(genes, sig_ids), collapse = "/"),
               stringsAsFactors = FALSE)
  }))
  res$p.adjust <- p.adjust(res$pvalue, method = "BH")
  res <- res[res$p.adjust <= 0.05, ]
  res <- res[order(res$p.adjust), ]
  cat("GO BP terms enriched (adj. P <= 0.05):", nrow(res), "\n")

  if (nrow(res) > 0) {
    gsq <- dbConnect(RSQLite::SQLite(), system.file("extdata", "GO.sqlite", package = "GO.db"))
    tn <- dbGetQuery(gsq, sprintf("SELECT go_id, term FROM go_term WHERE go_id IN (%s)",
                     paste(sprintf("'%s'", res$ID), collapse = ",")))
    dbDisconnect(gsq)
    res$Description <- tn$term[match(res$ID, tn$go_id)]
    e2s <- symtab$symbol[match(univ_ids, symtab$gene_id)]; names(e2s) <- univ_ids
    res$GeneRatio <- paste0(res$Count, "/", K)
    res$BgRatio   <- paste0(res$termSize, "/", N)
    res$geneID <- vapply(strsplit(res$geneID, "/"),
      function(x) paste(e2s[x], collapse = "/"), character(1))
    go_out <- res[, c("ID", "Description", "GeneRatio", "BgRatio",
                      "pvalue", "p.adjust", "Count", "geneID")]
    write.csv(go_out, "results/GO_BP_enrichment.csv", row.names = FALSE)

    top15 <- head(go_out, 15)
    top15$GeneRatioNum <- sapply(strsplit(top15$GeneRatio, "/"),
                                 function(x) as.numeric(x[1]) / as.numeric(x[2]))
    top15$Description <- factor(top15$Description, levels = rev(top15$Description))
    p_go <- ggplot(top15, aes(GeneRatioNum, Description, size = Count, color = p.adjust)) +
      geom_point() +
      scale_color_gradient(low = "red", high = "blue", trans = "log10") +
      labs(x = "Gene Ratio", y = NULL,
           title = "GO Biological Process enrichment (top 15)",
           color = "adj. p-value", size = "Gene count") +
      theme_bw(base_size = 11)
    ggsave("results/GO_BP_dotplot.png", p_go, width = 9, height = 7, dpi = 300)
  } else {
    message("No significant GO terms found.")
  }
} else {
  message("No DEGs at the chosen cutoffs; skipping GO enrichment.")
}

writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
cat("Done. See the results/ folder.\n")
