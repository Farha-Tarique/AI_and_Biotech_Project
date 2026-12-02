# GO and KEGG over-representation of the paired DEGs (Fig. 4, Table S-enrichment).
# Usage: Rscript enrichment.R OUT_DIR REFERENCE_DATA_DIR
# Universe = all genes tested by DESeq2. KEGG uses the frozen snapshot in reference_data/,
# not a live download, so results do not change with KEGG releases.
suppressPackageStartupMessages({
  library(clusterProfiler); library(org.Hs.eg.db); library(enrichplot); library(ggplot2)
})
args <- commandArgs(trailingOnly = TRUE)
out <- args[1]; ref <- args[2]
set.seed(1)

all_genes <- read.csv(file.path(out, "deseq2_paired_all_genes.csv"), row.names = 1)
deg <- read.csv(file.path(out, "deseq2_paired_DEGs.csv"), row.names = 1)
universe <- rownames(all_genes)
sets <- list(all = rownames(deg),
             up = rownames(deg)[deg$log2FoldChange > 0],
             down = rownames(deg)[deg$log2FoldChange < 0])

to_entrez <- function(ids) {
  m <- suppressMessages(bitr(ids, "ENSEMBL", "ENTREZID", OrgDb = org.Hs.eg.db))
  unique(m$ENTREZID)
}
kegg_t2g <- read.delim(file.path(ref, "kegg_hsa_gene2pathway.tsv"), header = FALSE, col.names = c("gene", "term"))
kegg_t2g <- data.frame(term = sub("path:", "", kegg_t2g$term), gene = sub("hsa:", "", kegg_t2g$gene))
kegg_t2n <- read.delim(file.path(ref, "kegg_hsa_pathway_names.tsv"), header = FALSE, col.names = c("term", "name"))
kegg_t2n$name <- sub(" - Homo sapiens \\(human\\)$", "", kegg_t2n$name)

univ_entrez <- to_entrez(universe)
mapping <- data.frame(set = c("universe", names(sets)),
                      n_ensembl = c(length(universe), lengths(sets)),
                      n_entrez = c(length(univ_entrez), sapply(sets, function(s) length(to_entrez(s)))))
write.csv(mapping, file.path(out, "enrichment_id_mapping.csv"), row.names = FALSE)

for (nm in names(sets)) {
  ego <- enrichGO(sets[[nm]], OrgDb = org.Hs.eg.db, keyType = "ENSEMBL", ont = "ALL", universe = universe,
                  pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05, readable = TRUE)
  ekg <- enricher(to_entrez(sets[[nm]]), TERM2GENE = kegg_t2g, TERM2NAME = kegg_t2n, universe = univ_entrez,
                  pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05)
  write.csv(as.data.frame(ego), file.path(out, sprintf("go_enrichment_%s_DEGs.csv", nm)), row.names = FALSE)
  write.csv(as.data.frame(ekg), file.path(out, sprintf("kegg_enrichment_%s_DEGs.csv", nm)), row.names = FALSE)
  cat(sprintf("%-4s DEGs: %d genes; GO terms (BH q<0.05): %d; KEGG pathways: %d\n",
              nm, length(sets[[nm]]), nrow(as.data.frame(ego)), nrow(as.data.frame(ekg))))
  if (nm != "all") next
  n_up <- length(sets$up); n_down <- length(sets$down)
  cap <- sprintf("Paired DESeq2, tumour vs matched normal (72 vs 72 patients).\nDEGs: BH-adjusted P < 0.05 and |log2FC| >= 1 (n = %d; %d up, %d down).\nUniverse = %d tested genes; one-sided hypergeometric test, BH adjustment.",
                 length(sets$all), n_up, n_down, length(universe))
  if (nrow(as.data.frame(ego)) > 0) {
    p <- dotplot(ego, split = "ONTOLOGY", showCategory = 8, label_format = 45) +
      facet_grid(ONTOLOGY ~ ., scales = "free_y", space = "free_y") +
      labs(title = "GO enrichment of paired DEGs", caption = cap, x = "Gene ratio") +
      theme(axis.text.y = element_text(size = 11), plot.caption = element_text(hjust = 0, size = 10), plot.caption.position = "plot")
    ggsave(file.path(out, "Fig4A_GO_dotplot.png"), p, width = 9, height = 10, dpi = 600)
    ggsave(file.path(out, "Fig4A_GO_dotplot.pdf"), p, width = 9, height = 10)
  }
  if (nrow(as.data.frame(ekg)) > 0) {
    p <- dotplot(ekg, showCategory = 15, label_format = 45) +
      labs(title = "KEGG pathway enrichment of paired DEGs",
           caption = paste0(cap, sprintf("\nKEGG snapshot: %s.", readLines(file.path(ref, "kegg_download_date.txt")))),
           x = "Gene ratio") +
      theme(axis.text.y = element_text(size = 11), plot.caption = element_text(hjust = 0, size = 10), plot.caption.position = "plot")
    ggsave(file.path(out, "Fig4B_KEGG_dotplot.png"), p, width = 9, height = 8, dpi = 600)
    ggsave(file.path(out, "Fig4B_KEGG_dotplot.pdf"), p, width = 9, height = 8)
  }
}
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo_enrichment.txt"))
