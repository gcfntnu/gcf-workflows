# satuRn for rnaseq/analysis/scripts/dtu.R, as its vignette writes it: filterByExpr on the counts as stored (no division:
# satuRn does not use Salmon's draws), genes with at least two transcripts left, fitDTU (quasi-binomial models of each
# transcript's share of its gene) on the frame's design, testDTU per contrast. Contrasts are positional (one row per design
# column, in design order). The p-value is satuRn's empirical one, or its regular one where a contrast has fewer than 500
# tested transcripts (testDTU computes no empirical one there). No gene-level test.
dtu_fit <- function(counts, overdispersion, genes, design, contrasts, block = NULL) {
  filtered <- edgeR::filterByExpr(counts, design)
  multi <- filtered & genes %in% genes[filtered][duplicated(genes[filtered])]
  dimnames(design) <- list(colnames(counts), paste0('d', seq_len(ncol(design))))  # syntactic names; the formula rebuilds the frame's design
  formula <- reformulate(colnames(design), intercept = FALSE)
  se <- SummarizedExperiment::SummarizedExperiment(list(counts = counts[multi, , drop = FALSE]), colData = S4Vectors::DataFrame(design, check.names = FALSE),
                                                   rowData = S4Vectors::DataFrame(isoform_id = rownames(counts)[multi], gene_id = genes[multi]))
  rownames(se) <- rownames(counts)[multi]
  if (!isTRUE(all.equal(unname(model.matrix(formula, as.data.frame(design))), unname(design), check.attributes = FALSE))) fail('satuRn: the design does not rebuild from its columns')
  se <- satuRn::fitDTU(se, formula = formula, verbose = FALSE)
  L <- contrasts
  colnames(L) <- paste0('c', seq_len(ncol(L)))
  pdf(NULL)  # testDTU draws its diagnostic plots always
  se <- suppressWarnings(satuRn::testDTU(se, contrasts = L))
  invisible(dev.off())
  empirical <- setNames(logical(ncol(L)), colnames(contrasts))
  transcripts <- lapply(setNames(seq_len(ncol(L)), colnames(contrasts)), function(i) {
    r <- SummarizedExperiment::rowData(se)[[paste0('fitDTUResult_', colnames(L)[i])]]
    empirical[i] <<- any(!is.na(r$empirical_pval))
    data.frame(transcript_id = rownames(se), usage_change = r$estimates, statistic = r$t, pvalue = if (empirical[i]) r$empirical_pval else r$pval, se = r$se, df = r$df)
  })
  list(filtered = rownames(counts)[filtered], packages = c('satuRn', 'edgeR'), transcripts = transcripts, genes = NULL,
       record = list(name = 'saturn', steps = 'filterByExpr on the counts as stored, genes with at least two transcripts, fitDTU, testDTU',
                     usage_change = "log odds ratio (natural log) of the transcript's share of its gene (satuRn's estimates)", statistic = 't',
                     pvalue = as.list(ifelse(empirical, 'empirical (empirical_pval)', 'regular (pval): fewer than 500 tested transcripts'))))
}
