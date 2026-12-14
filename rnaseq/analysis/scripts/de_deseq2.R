# DESeq2 for rnaseq/analysis/scripts/de.R, as DESeq2's vignette writes it for tximport's import: DESeqDataSetFromTximport
# rounds the counts and turns the lengths into normalization factors; DESeq on the frame's design matrix (Wald test, no
# fold-change shrinkage); results per contrast, with its independent filtering at alpha and lfcThreshold when lfc > 0.
# Transcripts the same way, from their counts and effective lengths (tximport's txOut import has the same form).
de_fit <- function(txi, coldata, design, contrasts, adjust, alpha, lfc, block = NULL) {
  dds <- suppressMessages(DESeq2::DESeqDataSetFromTximport(txi, coldata, ~ 1))
  dds <- DESeq2::DESeq(dds, full = design, quiet = TRUE)
  tables <- sapply(colnames(contrasts), function(name) {
    r <- DESeq2::results(dds, contrast = contrasts[, name], alpha = alpha, pAdjustMethod = adjust, lfcThreshold = lfc)
    t <- data.frame(id = rownames(r), log2FC = r$log2FoldChange, mean = r$baseMean, statistic = r$stat, pvalue = r$pvalue,
                    padj = r$padj, lfcSE = r$lfcSE)
    t[order(t$pvalue), ]
  }, simplify = FALSE)
  list(tables = tables, tested = sum(!is.na(tables[[1]]$pvalue)), packages = 'DESeq2',
       record = list(name = 'deseq2', steps = 'DESeqDataSetFromTximport (lengths as normalization factors), DESeq (Wald), results',
                     mean = 'baseMean: mean of normalized counts', statistic = 'Wald', independent_filtering_alpha = alpha))
}
