suppressPackageStartupMessages({
  library(DESeq2)
  library(clusterProfiler)
  library(org.Hs.eg.db)
})

counts  <- as.matrix(read.csv("counts_featureCounts.csv", row.names = 1, check.names = FALSE))
samples <- read.csv("sample_sheet.csv", row.names = 1)
samples <- samples[colnames(counts), ]
samples$patient <- factor(samples$patient)
samples$tissue  <- relevel(factor(samples$tissue), ref = "normal")

dds  <- DESeqDataSetFromMatrix(counts, samples, design = ~ patient + tissue)
keep <- rowSums(counts(dds) >= 10) >= 72
dds  <- DESeq(dds[keep, ])

res <- results(dds, contrast = c("tissue", "tumour", "normal"), alpha = 0.05, pAdjustMethod = "BH")
res <- lfcShrink(dds, coef = "tissue_tumour_vs_normal", res = res, type = "apeglm")
res_df <- as.data.frame(res)
res_df$ensembl <- sub("\\..*", "", rownames(res_df))
deg <- subset(res_df, padj < 0.05 & abs(log2FoldChange) >= 1)

write.csv(res_df, "deseq2_all_genes.csv")
write.csv(deg, "deseq2_DEGs.csv")
cat("Genes tested:", nrow(res_df), "\nDEGs:", nrow(deg),
    "\nUp:", sum(deg$log2FoldChange > 0), "\nDown:", sum(deg$log2FoldChange < 0), "\n")

vsd <- vst(dds, blind = FALSE)
write.csv(assay(vsd), "vst_matrix.csv")

universe <- res_df$ensembl
ego <- enrichGO(deg$ensembl, OrgDb = org.Hs.eg.db, keyType = "ENSEMBL", ont = "ALL",
                universe = universe, pAdjustMethod = "BH", qvalueCutoff = 0.05, readable = TRUE)
write.csv(as.data.frame(ego), "go_enrichment.csv")

ids  <- bitr(deg$ensembl, "ENSEMBL", "ENTREZID", OrgDb = org.Hs.eg.db)
univ <- bitr(universe, "ENSEMBL", "ENTREZID", OrgDb = org.Hs.eg.db)
ekegg <- enrichKEGG(ids$ENTREZID, organism = "hsa", universe = univ$ENTREZID, pAdjustMethod = "BH")
write.csv(as.data.frame(ekegg), "kegg_enrichment.csv")

writeLines(capture.output(sessionInfo()), "sessionInfo_R.txt")
