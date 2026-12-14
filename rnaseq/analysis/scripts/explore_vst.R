# vst for rnaseq/analysis/scripts/explore.R, as DESeq2's vignette writes it for tximport's import: DESeqDataSetFromTximport
# rounds the counts and turns the lengths into normalization factors; varianceStabilizingTransformation(blind = FALSE)
# estimates the dispersion trend on the design of the roles over every gene (vst() would subsample 1000 and stop on fewer).
explore_transform <- function(txi, design) {
  dds <- suppressMessages(DESeq2::DESeqDataSetFromTximport(txi, data.frame(row.names = colnames(txi$counts), sample = colnames(txi$counts)), ~ 1))
  DESeq2::design(dds) <- design
  vsd <- suppressMessages(DESeq2::varianceStabilizingTransformation(dds, blind = FALSE))
  list(values = SummarizedExperiment::assay(vsd), packages = 'DESeq2',
       record = list(name = 'vst', steps = 'DESeqDataSetFromTximport (lengths as normalization factors), varianceStabilizingTransformation(blind = FALSE)', unit = 'log2 scale'))
}
