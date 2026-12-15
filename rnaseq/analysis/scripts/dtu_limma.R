# limma's diffSplice for rnaseq/analysis/scripts/dtu.R, on a voom fit of the counts divided by each transcript's
# overdispersion, as edgeR's User's Guide writes differential transcript usage (sections 2.20 and 4.6.9) with limma's fit
# in place of edgeR's: filterByExpr, TMM, voomLmFit (with --block, the correlation within units), contrasts.fit,
# diffSplice, topSplice: test = 't' for transcripts, test = 'F' for genes. diffSplice leaves out genes with one transcript
# after the filter.
dtu_fit <- function(counts, overdispersion, genes, design, contrasts, block = NULL) {
  y <- edgeR::DGEList(counts / overdispersion, genes = data.frame(transcript_id = rownames(counts), gene_id = genes))
  y <- edgeR::normLibSizes(y[filtered <- edgeR::filterByExpr(y, design), , keep.lib.sizes = FALSE], method = 'TMM')
  fit <- edgeR::voomLmFit(y, design, block = block)
  ds <- limma::diffSplice(limma::contrasts.fit(fit, contrasts), geneid = 'gene_id', exonid = 'transcript_id', verbose = FALSE)
  list(filtered = rownames(counts)[filtered], packages = c('edgeR', 'limma'),
       transcripts = lapply(setNames(nm = colnames(contrasts)), function(name) with(limma::topSplice(ds, coef = name, test = 't', number = Inf),
                                                                                     data.frame(transcript_id, usage_change = logFC, statistic = t, pvalue = P.Value))),
       genes = lapply(setNames(nm = colnames(contrasts)), function(name) with(limma::topSplice(ds, coef = name, test = 'F', number = Inf),
                                                                               data.frame(gene_id, statistic = F, pvalue = P.Value))),
       record = list(name = 'limma-diffsplice', steps = 'DGEList of the counts divided by the overdispersion, filterByExpr, TMM, voomLmFit, contrasts.fit, diffSplice, topSplice',
                     usage_change = "log2 fold change of the transcript minus its gene's (diffSplice's logFC)", statistic = 'moderated t (transcripts), F (genes)',
                     block_correlation = fit$correlation))
}
