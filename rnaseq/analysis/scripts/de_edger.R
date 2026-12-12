# edgeR quasi-likelihood for rnaseq/analysis/scripts/de.R, as edgeR's guide writes it for tximport's import: the lengths
# enter as the offset of DGEListFromTximport, kept through filterByExpr's subset; TMM factors; glmQLFit; glmQLFTest, or
# glmTreat when lfc > 0 (which reports no statistic).
de_fit <- function(txi, coldata, design, contrasts, adjust, alpha, lfc, block = NULL) {
  y <- edgeR::DGEListFromTximport(txi)
  y <- edgeR::normLibSizes(y[edgeR::filterByExpr(y, design), , keep.lib.sizes = FALSE], method = 'TMM')
  fit <- edgeR::glmQLFit(y, design)
  tables <- sapply(colnames(contrasts), function(name) {
    test <- if (lfc > 0) edgeR::glmTreat(fit, contrast = contrasts[, name], lfc = lfc) else edgeR::glmQLFTest(fit, contrast = contrasts[, name])
    t <- edgeR::topTags(test, n = Inf)$table
    data.frame(gene_id = rownames(t), log2FC = t$logFC, mean = t$logCPM, statistic = if (is.null(t[['F']])) NA_real_ else t[['F']],  # exact: t$F would match FDR
               pvalue = t$PValue, padj = p.adjust(t$PValue, adjust))
  }, simplify = FALSE)
  list(tables = tables, tested = nrow(y), packages = 'edgeR',
       record = list(name = 'edger-qlf', steps = paste('DGEListFromTximport (lengths as offset), filterByExpr, TMM, glmQLFit,',
                                                       if (lfc > 0) 'glmTreat' else 'glmQLFTest'),
                     mean = 'logCPM: average log2 CPM', statistic = 'quasi-likelihood F'))
}
