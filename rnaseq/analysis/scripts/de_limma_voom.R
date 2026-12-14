# limma-voom for rnaseq/analysis/scripts/de.R, as edgeR's and limma's guides write it for tximport's import: the lengths
# enter as the offset of DGEListFromTximport, kept through filterByExpr's subset; TMM factors; voomLmFit (with --block, the
# correlation within units); contrasts.fit; eBayes, or treat when lfc > 0. At transcript level a DGEList of the counts
# divided by each transcript's overdispersion, no length offset, as edgeR's User's Guide (4.6.3) builds it; catchSalmon's
# manual page: divided counts enter pipelines designed for gene-level counts. The rest as for genes.
de_fit <- function(txi, coldata, design, contrasts, adjust, alpha, lfc, block = NULL) {
  y <- if (is.null(txi$overdispersion)) edgeR::DGEListFromTximport(txi) else edgeR::DGEList(txi$counts / txi$overdispersion)
  y <- edgeR::normLibSizes(y[edgeR::filterByExpr(y, design), , keep.lib.sizes = FALSE], method = 'TMM')
  fit <- edgeR::voomLmFit(y, design, block = block)
  fit2 <- limma::contrasts.fit(fit, contrasts)
  fit2 <- if (lfc > 0) limma::treat(fit2, lfc = lfc) else limma::eBayes(fit2)
  tables <- sapply(colnames(contrasts), function(name) {
    t <- if (lfc > 0) limma::topTreat(fit2, coef = name, number = Inf, adjust.method = adjust)
         else limma::topTable(fit2, coef = name, number = Inf, adjust.method = adjust)
    data.frame(id = rownames(t), log2FC = t$logFC, mean = t$AveExpr, statistic = t$t, pvalue = t$P.Value, padj = t$adj.P.Val)
  }, simplify = FALSE)
  list(tables = tables, tested = nrow(y), packages = c('edgeR', 'limma'),
       record = list(name = 'limma-voom', steps = paste(if (is.null(txi$overdispersion)) 'DGEListFromTximport (lengths as offset),' else 'DGEList of the counts divided by the overdispersion,', 'filterByExpr, TMM, voomLmFit,',
                                                        'contrasts.fit,', if (lfc > 0) 'treat' else 'eBayes'),
                     mean = 'AveExpr: mean log2 CPM', statistic = 'moderated t', block_correlation = fit$correlation))
}
