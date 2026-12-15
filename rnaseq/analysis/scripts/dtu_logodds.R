# Small RNA's usage model (smallrna/analysis/scripts/de.R, "isomir and usage models" in smallrna/docs/differential-
# expression.md) for rnaseq/analysis/scripts/dtu.R, on the counts as stored (no draws): DTU's filter (filterByExpr, then
# genes with at least two transcripts); per transcript and sample the log odds against the rest of its gene,
# log2((y + 0.5) / (N - y + 0.5)), N the gene's total over all its transcripts in the object; lmFit without weights,
# contrasts.fit, eBayes with the prior trended on the mean binomial information; Simes over a gene's transcripts. Unlike
# small RNA, a sample where the gene has fewer than 10 reads (filterByExpr's default count) gives no observation (NA).
dtu_fit <- function(counts, overdispersion, genes, design, contrasts, block = NULL) {
  filtered <- edgeR::filterByExpr(counts, design)
  multi <- filtered & genes %in% genes[filtered][duplicated(genes[filtered])]
  Y <- counts[multi, , drop = FALSE]
  N <- rowsum(counts, genes)[genes[multi], , drop = FALSE]  # never the kept transcripts' sum
  N[N < 10] <- NA  # a gene off in a sample but for stray reads is not a change in usage
  others <- pmax(N - Y, 0)
  E <- matrix(log2((Y + 0.5) / (others + 0.5)), nrow(Y), dimnames = dimnames(Y))
  info <- log2(Y * others / N + 0.5)  # the binomial information N p (1 - p)
  fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(E, design), contrasts), trend = rowMeans(info, na.rm = TRUE))
  simes <- function(p) { p <- sort(p); if (length(p)) min(length(p) * p / seq_along(p)) else NA_real_ }  # NA: nothing estimable in the gene
  list(filtered = rownames(counts)[filtered], packages = c('limma', 'edgeR'),
       transcripts = lapply(setNames(nm = colnames(contrasts)), function(name)
         data.frame(transcript_id = rownames(E), usage_change = fit$coefficients[, name], statistic = fit$t[, name], pvalue = fit$p.value[, name])),
       genes = lapply(setNames(nm = colnames(contrasts)), function(name) {
         p <- tapply(fit$p.value[, name], genes[multi], simes)
         data.frame(gene_id = names(p), statistic = NA_real_, pvalue = as.vector(p))
       }),
       record = list(name = 'limma-logodds', steps = 'filterByExpr on the counts as stored, genes with at least two transcripts, log odds against the rest of the gene, lmFit, contrasts.fit, eBayes (trended), Simes per gene',
                     usage_change = "log2 odds ratio of the transcript against the rest of its gene", statistic = 'moderated t (transcripts); genes: Simes, no statistic'))
}
