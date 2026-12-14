#!/usr/bin/env Rscript
# Figures of the sample relationships in one transformed table, the common step of the exploratory analysis
# (rnaseq/docs/exploratory-analysis.md). It reads only `--transformed` (gene_id, gene_name, then one column per sample,
# on a log scale) and `--samples` (Sample_ID and the role columns, read as text), and takes the roles as arguments, so any
# workflow's transform can call it. Base graphics, limma and matrixStats (the r-analysis image).
# Features are the --top most variable genes of each view. With --batch every figure and table comes twice: as measured,
# and after limma::removeBatchEffect removes the batch columns (sum-coded) with condition, covariates and continuous protected.
IO <- c('transformed', 'samples', 'pca', 'scores', 'loadings', 'mds', 'distances', 'associations')
MODEL <- c('condition', 'covariates', 'continuous', 'batch', 'pairs', 'top')

fail <- function(...) { message('explore_figures.R: ', ...); quit(save = 'no', status = 1) }
as_list <- function(value) if (is.null(value)) character() else strsplit(value, ',', fixed = TRUE)[[1]]

argv <- commandArgs(trailingOnly = TRUE)
m <- regmatches(argv, regexec('^--([A-Za-z][A-Za-z0-9_]*)=(.+)$', argv))
bad <- argv[lengths(m) == 0 | !vapply(m, `[`, '', 2) %in% c(IO, MODEL)]
if (length(bad)) fail('not one of --', paste(c(IO, MODEL), collapse = '=, --'), '=: ', paste(bad, collapse = ' '))
args <- setNames(lapply(m, `[`, 3), vapply(m, `[`, '', 2))
if (anyDuplicated(names(args))) fail('given twice: --', names(args)[duplicated(names(args))][1])
if (length(missing <- setdiff(c(IO, 'condition', 'top'), names(args)))) fail('missing --', paste(missing, collapse = ', --'))
top <- suppressWarnings(as.integer(args$top))
if (!isTRUE(top >= 2 && as.character(top) == args$top)) fail('--top=', args$top, ' must be a whole number of at least 2')

samples <- read.delim(args$samples, colClasses = 'character', check.names = FALSE, na.strings = character())
tab <- read.delim(args$transformed, check.names = FALSE, colClasses = c(gene_id = 'character', gene_name = 'character'), na.strings = '')
roles <- list(condition = args$condition, covariates = as_list(args$covariates), continuous = as_list(args$continuous), batch = as_list(args$batch),
              pairs = args$pairs)
columns <- unlist(roles, use.names = FALSE)
if (length(absent <- setdiff(columns, names(samples)))) fail(args$samples, ': no columns ', paste(absent, collapse = ', '))
if (length(absent <- setdiff(samples$Sample_ID, names(tab)))) fail(args$transformed, ': no columns for the samples ', paste(absent, collapse = ', '))
x <- as.matrix(tab[samples$Sample_ID])
rownames(x) <- tab$gene_id
value <- function(v) if (v %in% roles$continuous) as.numeric(samples[[v]]) else factor(samples[[v]])
condition <- factor(samples[[roles$condition]])
marker <- c(roles$batch, roles$pairs)[1]  # the symbol: the first batch column, else pairs
colour <- setNames(grDevices::hcl.colors(max(2, nlevels(condition)), 'Dark 3')[seq_len(nlevels(condition))], levels(condition))[condition]
symbol <- if (is.na(marker)) rep(16, nrow(samples)) else c(16, 17, 15, 18, 3, 4, 8, 1, 2, 0, 5, 6)[(as.integer(factor(samples[[marker]])) - 1) %% 12 + 1]

views <- list(measured = x)
if (length(roles$batch)) {
  protect <- c(if (nlevels(condition) > 1) roles$condition, roles$covariates, roles$continuous)
  frame <- data.frame(row.names = samples$Sample_ID)
  frame[protect] <- lapply(protect, value)
  sum_coded <- function(v) { f <- factor(samples[[v]]); stats::model.matrix(~ f, contrasts.arg = list(f = 'contr.sum'))[, -1, drop = FALSE] }
  views$batch_removed <- limma::removeBatchEffect(x, covariates = do.call(cbind, lapply(roles$batch, sum_coded)),
                                                  design = stats::model.matrix(as.formula(paste(c('~ 1', sprintf('`%s`', protect)), collapse = ' + ')), frame))
}
title <- c(measured = 'as measured', batch_removed = paste('batch removed:', paste(roles$batch, collapse = ', ')))
legend_right <- function(...) legend('topleft', inset = c(1.02, 0), xpd = TRUE, bty = 'n', cex = 0.75, ...)
key <- function(symbols = TRUE) {
  legend_right(legend = levels(condition), col = unique(colour[order(condition)]), pch = 15, title = roles$condition)
  if (symbols && !is.na(marker)) legend('bottomleft', inset = c(1.02, 0), xpd = TRUE, bty = 'n', cex = 0.75, title = marker,
                             legend = levels(factor(samples[[marker]])), pch = unique(symbol[order(factor(samples[[marker]]))]))
}

scores <- loadings <- associations <- list()
pdf(args$pca, width = 8, height = 6)
for (view in names(views)) {
  v <- views[[view]]
  features <- order(matrixStats::rowVars(v), decreasing = TRUE)[seq_len(min(top, nrow(v)))]
  pc <- prcomp(t(v[features, ]), center = TRUE)
  share <- pc$sdev^2 / sum(pc$sdev^2)
  k <- min(10, nrow(samples) - 1, ncol(pc$x))
  axis_label <- function(i) sprintf('PC%d (%.1f%%)', i, 100 * share[i])
  par(mar = c(5, 4, 4, 9))
  for (pair in list(1:2, 3:4)) if (max(pair) <= k) {
    plot(pc$x[, pair], col = colour, pch = symbol, xlab = axis_label(pair[1]), ylab = axis_label(pair[2]),
         main = sprintf('PCA, %s (%d genes)', title[[view]], length(features)))
    key()
  }
  barplot(100 * share[seq_len(k)], names.arg = paste0('PC', seq_len(k)), ylab = 'variance explained (%)', main = paste('Scree,', title[[view]]))
  scores[[view]] <- data.frame(view = view, Sample_ID = samples$Sample_ID, pc$x[, seq_len(k), drop = FALSE], check.names = FALSE)
  loadings[[view]] <- data.frame(view = view, gene_id = tab$gene_id[features], gene_name = tab$gene_name[features], pc$rotation[, seq_len(k), drop = FALSE], check.names = FALSE)
  associations[[view]] <- do.call(rbind, lapply(seq_len(k), function(i) do.call(rbind, lapply(columns, function(column) {
    y <- value(column)
    fit <- if (length(unique(y)) > 1) summary(lm(pc$x[, i] ~ y))
    data.frame(view = view, component = paste0('PC', i), component_variance = share[i], column = column,
               role = rep(names(roles), lengths(roles))[match(column, columns)],
               variance_explained = if (is.null(fit)) NA else fit$r.squared,
               p_value = if (is.null(fit)) NA else pf(fit$fstatistic[1], fit$fstatistic[2], fit$fstatistic[3], lower.tail = FALSE))
  }))))
}
invisible(dev.off())

pdf(args$mds, width = 8, height = 6)
for (view in names(views)) {
  par(mar = c(5, 4, 4, 9))
  limma::plotMDS(views[[view]], top = top, labels = samples$Sample_ID, col = colour, cex = 0.7,
                 main = sprintf('MDS, leading log2 fold change of the top %d genes, %s', top, title[[view]]))
  key(symbols = FALSE)
}
invisible(dev.off())

# sample distances (Euclidean, on the view's features), ordered by complete-linkage clustering, under one bar per role column
bar_colours <- function(column) {
  y <- value(column)
  if (column %in% roles$continuous) return(grDevices::hcl.colors(20, 'Blues 3', rev = TRUE)[cut(y, 20, labels = FALSE)])
  if (column == roles$condition) return(colour)
  grDevices::grey.colors(max(2, nlevels(y)), 0.25, 0.9)[as.integer(y)]  # greys, apart from the condition's colours
}
n <- nrow(samples)
pdf(args$distances, width = 8, height = 8)
for (view in names(views)) {
  v <- views[[view]]
  d <- as.matrix(dist(t(v[order(matrixStats::rowVars(v), decreasing = TRUE)[seq_len(min(top, nrow(v)))], ])))
  tree <- hclust(as.dist(d))
  o <- tree$order
  layout(matrix(1:3), heights = c(1.2, 0.12 * length(columns) + 0.1, 4))
  par(mar = c(0, 8, 3, 9))
  plot(as.dendrogram(tree), leaflab = 'none', xlim = c(0.5, n + 0.5), xaxs = 'i', yaxt = 'n', main = paste('Sample distances,', title[[view]]))
  par(mar = c(0.2, 8, 0.2, 9))
  plot.new(); plot.window(xlim = c(0.5, n + 0.5), ylim = c(0.5, length(columns) + 0.5), xaxs = 'i', yaxs = 'i')
  for (j in seq_along(columns)) {
    rect(seq_len(n) - 0.5, j - 0.5, seq_len(n) + 0.5, j + 0.5, col = bar_colours(columns[j])[o], border = NA)
    axis(2, at = j, labels = columns[j], las = 1, tick = FALSE, cex.axis = 0.7)
  }
  par(mar = c(7, 8, 0, 9))
  image(seq_len(n), seq_len(n), d[o, rev(o)], col = grDevices::hcl.colors(50, 'YlOrRd', rev = TRUE), axes = FALSE, xlab = '', ylab = '')
  axis(1, seq_len(n), samples$Sample_ID[o], las = 2, cex.axis = 0.6, tick = FALSE)
  axis(2, seq_len(n), samples$Sample_ID[rev(o)], las = 1, cex.axis = 0.6, tick = FALSE)
  legend('bottomleft', inset = c(1.02, 0), xpd = TRUE, bty = 'n', cex = 0.75, title = 'distance', border = NA,
         legend = signif(range(d), 3), fill = grDevices::hcl.colors(50, 'YlOrRd', rev = TRUE)[c(1, 50)])
  factors <- setdiff(columns, roles$continuous)
  legend_right(legend = unlist(lapply(factors, function(v) paste0(v, ': ', levels(value(v))))),
               fill = unlist(lapply(factors, function(v) unique(bar_colours(v)[order(value(v))]))), border = NA)
}
invisible(dev.off())

write.table(do.call(rbind, scores), args$scores, sep = '\t', quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, loadings), args$loadings, sep = '\t', quote = FALSE, row.names = FALSE, na = '')
write.table(do.call(rbind, associations), args$associations, sep = '\t', quote = FALSE, row.names = FALSE, na = '')
