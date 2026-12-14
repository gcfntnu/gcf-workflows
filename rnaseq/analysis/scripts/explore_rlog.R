# rlog for rnaseq/analysis/scripts/explore.R, imported as explore_vst.R imports: DESeqDataSetFromTximport rounds the
# counts and turns the lengths into normalization factors; rlog(blind = FALSE) estimates the dispersion trend on the
# design of the roles over every gene. It fits a model per gene and sample, slow with many samples (DESeq2's advice:
# vst above about 30).
explore_transform <- function(txi, design) {
  dds <- suppressMessages(DESeq2::DESeqDataSetFromTximport(txi, data.frame(row.names = colnames(txi$counts), sample = colnames(txi$counts)), ~ 1))
  DESeq2::design(dds) <- design
  rld <- suppressMessages(DESeq2::rlog(dds, blind = FALSE))
  list(values = SummarizedExperiment::assay(rld), packages = 'DESeq2',
       record = list(name = 'rlog', steps = 'DESeqDataSetFromTximport (lengths as normalization factors), rlog(blind = FALSE)', unit = 'log2 scale'))
}
