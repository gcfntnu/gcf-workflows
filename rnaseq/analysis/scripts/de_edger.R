# edgeR quasi-likelihood for rnaseq/analysis/scripts/de.R, as edgeR's guide writes it for tximport's import: the lengths
# enter as the offset of DGEListFromTximport, kept through filterByExpr's subset; TMM factors; glmQLFit; glmQLFTest, or
# glmTreat when lfc > 0 (which reports no statistic). At transcript level as edgeR's User's Guide writes differential
# transcript expression (sections 2.19 and 4.6.3): a DGEList of the counts divided by each transcript's overdispersion
# (catchSalmon, in de.R), no length offset; the rest as for genes.
de_fit <- function(txi, coldata, design, contrasts, adjust, alpha, lfc, block = NULL) {
  y <- if (is.null(txi$overdispersion)) edgeR::DGEListFromTximport(txi) else edgeR::DGEList(txi$counts / txi$overdispersion)
  y <- edgeR::normLibSizes(y[edgeR::filterByExpr(y, design), , keep.lib.sizes = FALSE], method = 'TMM')
  fit <- edgeR::glmQLFit(y, design)
  tables <- sapply(colnames(contrasts), function(name) {
    test <- if (lfc > 0) edgeR::glmTreat(fit, contrast = contrasts[, name], lfc = lfc) else edgeR::glmQLFTest(fit, contrast = contrasts[, name])
    t <- edgeR::topTags(test, n = Inf)$table
    data.frame(id = rownames(t), log2FC = t$logFC, mean = t$logCPM, statistic = if (is.null(t[['F']])) NA_real_ else t[['F']],  # exact: t$F would match FDR
               pvalue = t$PValue, padj = p.adjust(t$PValue, adjust))
  }, simplify = FALSE)
  list(tables = tables, tested = nrow(y), packages = 'edgeR',
       record = c(list(name = 'edger-qlf', steps = paste(if (is.null(txi$overdispersion)) 'DGEListFromTximport (lengths as offset),' else 'DGEList of the counts divided by the overdispersion,', 'filterByExpr, TMM, glmQLFit,',
                                                       if (lfc > 0) 'glmTreat' else 'glmQLFTest'),
                     mean = 'logCPM: average log2 CPM', statistic = 'quasi-likelihood F'),
                  if (!is.null(txi$overdispersion)) list(fit = "glmQLFit without robust, as for genes (edgeR's DTE case study, User's Guide 4.6.8, uses robust = TRUE)")))
}
