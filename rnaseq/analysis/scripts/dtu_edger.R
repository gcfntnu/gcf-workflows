# edgeR's diffSplice for rnaseq/analysis/scripts/dtu.R, as edgeR's User's Guide writes differential transcript usage
# (sections 2.20 and 4.6.9): a DGEList of the counts divided by each transcript's overdispersion (catchSalmon, in dtu.R),
# filterByExpr, TMM, glmQLFit (without robust, as DE's transcript models), then per contrast diffSplice (limma's generic,
# edgeR's method for the fit) and topSplice: test = 't' for transcripts (each against the gene's other transcripts),
# test = 'F' for genes. diffSplice leaves out genes with one transcript after the filter. Its logFC is in natural log for
# an edgeR fit (glmQLFit's coefficients), so usage_change divides it by log(2).
dtu_fit <- function(counts, overdispersion, genes, design, contrasts, block = NULL) {
  y <- edgeR::DGEList(counts / overdispersion, genes = data.frame(transcript_id = rownames(counts), gene_id = genes))
  y <- edgeR::normLibSizes(y[filtered <- edgeR::filterByExpr(y, design), , keep.lib.sizes = FALSE], method = 'TMM')
  fit <- edgeR::glmQLFit(y, design)
  splice <- lapply(setNames(nm = colnames(contrasts)), function(name)
    limma::diffSplice(fit, contrast = contrasts[, name], geneid = 'gene_id', exonid = 'transcript_id', verbose = FALSE))
  list(filtered = rownames(counts)[filtered], packages = c('edgeR', 'limma'),
       transcripts = lapply(splice, function(ds) with(limma::topSplice(ds, test = 't', number = Inf),
                                                       data.frame(transcript_id, usage_change = logFC / log(2), statistic = t, pvalue = P.Value))),
       genes = lapply(splice, function(ds) with(limma::topSplice(ds, test = 'F', number = Inf), data.frame(gene_id, statistic = F, pvalue = P.Value))),
       record = list(name = 'edger-diffsplice', steps = 'DGEList of the counts divided by the overdispersion, filterByExpr, TMM, glmQLFit (no robust), diffSplice per contrast, topSplice',
                     usage_change = "log2 fold change of the transcript minus its gene's (diffSplice's logFC / log(2))", statistic = 't (transcripts), quasi-likelihood F (genes)'))
}
