#!/usr/bin/env Rscript
# Gene-level differential expression of a bulk RNA-seq project for one statistical model (rnaseq/docs/differential-expression.md,
# docs/models.md). The frame: arguments, the gene modality of the MuData file (rnaseq/docs/anndata-contract.md: tximport's
# counts and effective lengths, as stored), samples, design and contrasts; then the model's method, a file of its own
# (de_limma_voom.R, de_edger.R, de_deseq2.R) defining de_fit(); then the results table, the volcano and the record.
# The model arrives as --<key>=<value> arguments with no defaults here (rnaseq/analysis/de.smk passes the model over
# de.defaults.yaml); every flag must be exactly one of these.
suppressPackageStartupMessages(library(jsonlite))

IO <- c('name', 'object', 'results', 'volcano', 'record')
MODEL <- c('method', 'condition', 'ref_level', 'contrasts', 'covariates', 'continuous', 'batch', 'pairs', 'block', 'formula', 'subset', 'exclude', 'alpha', 'adjust', 'lfc')
REQUIRED <- c(IO, 'method', 'condition', 'ref_level', 'alpha', 'adjust', 'lfc')
METHODS <- c('limma-voom' = 'de_limma_voom.R', 'edger-qlf' = 'de_edger.R', deseq2 = 'de_deseq2.R')
ADJUST <- c('BH', 'BY', 'holm', 'hochberg', 'hommel', 'bonferroni', 'none')

fail <- function(...) { message('de.R: ', ...); quit(save = 'no', status = 1) }
as_list <- function(value) if (is.null(value)) character() else strsplit(value, ',', fixed = TRUE)[[1]]

argv <- commandArgs(trailingOnly = TRUE)
m <- regmatches(argv, regexec('^--([A-Za-z][A-Za-z0-9_]*)=(.+)$', argv))
bad <- argv[lengths(m) == 0 | !vapply(m, `[`, '', 2) %in% c(IO, MODEL)]
if (length(bad)) fail('not one of --', paste(c(IO, MODEL), collapse = '=, --'), '=: ', paste(bad, collapse = ' '))
args <- setNames(lapply(m, `[`, 3), vapply(m, `[`, '', 2))
if (anyDuplicated(names(args))) fail('given twice: --', names(args)[duplicated(names(args))][1])
if (length(missing <- setdiff(REQUIRED, names(args)))) fail('missing --', paste(missing, collapse = ', --'))
if (!args$method %in% names(METHODS)) fail('--method=', args$method, ' must be one of ', paste(names(METHODS), collapse = ', '))
if (!args$adjust %in% ADJUST) fail('--adjust=', args$adjust, ' must be one of ', paste(ADJUST, collapse = ', '))
alpha <- suppressWarnings(as.numeric(args$alpha))
lfc <- suppressWarnings(as.numeric(args$lfc))
if (!isTRUE(alpha > 0 && alpha < 1)) fail('--alpha=', args$alpha, ' must be a number between 0 and 1')
if (!isTRUE(is.finite(lfc) && lfc >= 0)) fail('--lfc=', args$lfc, ' must be a finite number of at least 0')
if (!is.null(args$block) && args$method != 'limma-voom') fail('--block (a correlation within units) is fitted by limma-voom only, not by ', args$method)
if (!is.null(args$block) && !is.null(args$pairs)) fail('--pairs and --block in one model: give one of them')
for (key in c('covariates', 'continuous', 'batch', 'pairs')) if (!is.null(args$formula) && !is.null(args[[key]])) fail('--formula replaces --', key, ': give one of them')

here <- dirname(normalizePath(sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1])))
engine <- c(frame = file.path(here, 'de.R'), method = file.path(here, METHODS[[args$method]]),
            reader = normalizePath(file.path(here, '..', '..', '..', 'common', 'scripts', 'read_h5mu.R')))
source(engine[['reader']])
source(engine[['method']])

# --- input: the gene modality, features × samples ----------------------------------------------------------------------
if (!file.exists(args$object)) fail(args$object, ': no such file')
object_md5 <- unname(tools::md5sum(args$object))
gene <- tryCatch(read_h5mu_modality(args$object, 'gene'), error = function(e) fail(args$object, ': ', conditionMessage(e)))
ids <- as.character(gene$obs_names)
counts <- t(as.matrix(gene$X))
if (is.null(gene$layers[['length']])) fail(args$object, ": mod['gene'] has no layers['length']")
len <- t(as.matrix(gene$layers[['length']]))
dimnames(counts) <- dimnames(len) <- list(as.character(gene$var_names), ids)
sheet <- data.frame(lapply(gene$obs, as.character), check.names = FALSE)
names(sheet) <- gsub('%25', '%', gsub('%2F', '/', names(gene$obs), fixed = TRUE), fixed = TRUE)
sheet$Sample_ID <- ids

# --- samples ------------------------------------------------------------------------------------------------------------
roles <- list(condition = args$condition, covariates = as_list(args$covariates), continuous = as_list(args$continuous), batch = as_list(args$batch),
              pairs = args$pairs, block = args$block)
columns <- unlist(roles)
formula <- NULL
if (!is.null(args$formula)) {  # as small RNA's engine reads it: forms the design cannot represent faithfully stop
  formula <- tryCatch(as.formula(args$formula), error = function(e) fail('--formula=', args$formula, ': ', conditionMessage(e)))
  if (length(formula) != 2) fail('--formula=', args$formula, ': a formula has no left-hand side here, such as ~ batch + treatment')
  if ('.' %in% all.vars(formula)) fail('--formula=', args$formula, ": '.' is not supported: name the variables")
  labels <- attr(terms(formula), 'term.labels')
  parsed <- lapply(labels, str2lang)
  head_of <- function(e) if (!is.call(e)) '' else if (is.call(e[[1]]) && as.character(e[[1]][[1]]) %in% c('::', ':::')) as.character(e[[1]][[3]]) else as.character(e[[1]])[1]
  heads <- vapply(parsed, head_of, '')
  if (any(heads %in% c('|', '||'))) fail('--formula=', args$formula, ': random-effect terms are not supported; use --block')
  if (!is.null(attr(terms(formula), 'offset')) || 'offset' %in% heads) fail('--formula=', args$formula, ': offset() is not supported')
  plain <- vapply(parsed, function(e) is.name(e) && identical(as.character(e), args$condition), TRUE)
  for (i in seq_along(labels)) {
    if (args$condition %in% all.vars(parsed[[i]]) && length(all.vars(parsed[[i]])) > 1)
      fail(sprintf("--formula=%s: the term '%s' combines the condition with another variable, so a contrast between its levels would be ambiguous", args$formula, labels[i]))
    if (identical(all.vars(parsed[[i]]), args$condition) && !plain[i])
      fail(sprintf("--formula=%s: the term '%s' transforms the condition; the condition is always a factor of its levels", args$formula, labels[i]))
  }
  if (!any(plain)) fail(sprintf("--formula=%s: the formula must contain the condition '%s' as a term of its own", args$formula, args$condition))
}
if (length(absent <- setdiff(c(columns, all.vars(formula)), names(sheet)))) fail("not sample-sheet columns: ", paste(absent, collapse = ', '))
if (anyDuplicated(columns)) fail('a column has one role: ', columns[duplicated(columns)][1], ' is named twice')
excluded <- as_list(args$exclude)
if (length(unknown <- setdiff(excluded, ids))) fail('--exclude: not samples of the object: ', paste(unknown, collapse = ', '))
keep <- !ids %in% excluded
if (!is.null(args$subset)) {
  typed <- data.frame(lapply(sheet, type.convert, as.is = TRUE), check.names = FALSE)
  for (v in c('Sample_ID', setdiff(columns, roles$continuous))) typed[[v]] <- sheet[[v]]  # factor columns compare as written ('00')
  chosen <- tryCatch(eval(parse(text = args$subset), typed, baseenv()), error = function(e) fail('--subset: ', conditionMessage(e)))
  if (!is.logical(chosen) || length(chosen) != length(ids) || anyNA(chosen)) fail('--subset=', args$subset, ': give TRUE or FALSE for every sample')
  keep <- keep & chosen
}
data <- sheet[keep, , drop = FALSE]
for (v in unique(c(columns, all.vars(formula)))) if (any(data[[v]] %in% c('', 'NA'))) fail("'", v, "' has no value for ", paste(data$Sample_ID[data[[v]] %in% c('', 'NA')], collapse = ', '))
for (v in roles$continuous) if (any(bad <- !is.finite(suppressWarnings(as.numeric(data[[v]])))))
  fail("--continuous=", v, ': not a number for ', paste(sprintf('%s (%s)', data$Sample_ID[bad], data[[v]][bad]), collapse = ', '))
used <- unique(data[[args$condition]])
if (!args$ref_level %in% used) fail('--ref_level=', args$ref_level, " has no samples of '", args$condition, "' after --subset and --exclude")
if (length(used) < 2) fail("'", args$condition, "' has fewer than two levels after --subset and --exclude")
condition <- factor(data[[args$condition]], levels = c(args$ref_level, sort(setdiff(used, args$ref_level), method = 'radix')))
if (!is.null(args$pairs)) {
  one <- names(which(tapply(as.character(condition), data[[args$pairs]], function(x) length(unique(x))) < 2))
  if (length(one)) fail("--pairs=", args$pairs, ': units with one level of the condition only (leave their samples out with --exclude): ', paste(one, collapse = ', '))
}

# --- design: ~ 0 + condition + covariates + continuous + batch + pairs; factors of the sheet's text, continuous as numbers ---
# (or ~ 0 + condition + the formula's other terms, on the sheet's text: a slope is written in it, as.numeric(age))
if (is.null(formula)) {
  terms <- c(roles$covariates, roles$continuous, roles$batch, roles$pairs)
  frame <- data.frame(condition)
  frame[terms] <- lapply(terms, function(v) if (v %in% roles$continuous) as.numeric(data[[v]]) else factor(data[[v]]))
  design_formula <- paste(c('~ 0 + condition', sprintf('`%s`', terms)), collapse = ' + ')
} else {
  terms <- labels[!plain]
  frame <- data
  frame[[name <- tail(make.unique(c(names(data), 'condition')), 1)]] <- condition  # a name no sample-sheet column has
  design_formula <- paste(c(sprintf('~ 0 + `%s`', name), terms), collapse = ' + ')
}
warned <- character()  # no sample may leave the design silently: a value a term cannot use (as.numeric('abc')) stops
frame <- tryCatch(withCallingHandlers(model.frame(as.formula(design_formula), frame, na.action = na.pass),
                                      warning = function(w) { warned <<- c(warned, conditionMessage(w)); invokeRestart('muffleWarning') }),
                  error = function(e) fail('the design: ', conditionMessage(e)))
if (any(gone <- !complete.cases(frame)) || length(warned))
  fail('the design has no usable value for ', paste(data$Sample_ID[gone], collapse = ', '), ' (', paste(unique(c(warned, 'a missing value')), collapse = '; '), ')')
design <- model.matrix(attr(frame, 'terms'), frame)
term_of <- c('condition', terms)[attr(design, 'assign')]
colnames(design) <- c(levels(condition), colnames(design)[-seq_len(nlevels(condition))])
rank <- qr(design)$rank
if (rank < ncol(design)) {
  gone <- colnames(design)[qr(design)$pivot[-seq_len(rank)]]
  fail('the design cannot be estimated: ', paste(unique(term_of[colnames(design) %in% gone]), collapse = ', '), ' confounded with earlier terms')
}
if (nrow(design) <= ncol(design)) fail('the design has ', ncol(design), ' columns for ', nrow(design), ' samples: no residual degrees of freedom')
colnames(design) <- make.names(colnames(design), unique = TRUE)

# --- contrasts: expressions over the condition's levels, by default every level against ref_level ----------------------
lv <- setNames(lapply(seq_len(nlevels(condition)), function(i) replace(numeric(ncol(design)), i, 1)), levels(condition))
contrast_names <- if (is.null(args$contrasts)) paste(levels(condition)[-1], '-', args$ref_level) else as_list(args$contrasts)
contrasts <- if (is.null(args$contrasts)) vapply(seq_len(nlevels(condition))[-1], function(i) lv[[i]] - lv[[1]], numeric(ncol(design))) else  # by level index
  vapply(contrast_names, function(x) {
  w <- tryCatch(eval(str2lang(x), lv, baseenv()), error = function(e) fail('--contrasts: ', x, ': ', conditionMessage(e), " (names: levels of '", args$condition, "')"))
  if (!is.numeric(w) || all(w == 0) || abs(sum(w)) > 1e-8) fail('--contrasts: ', x, ': not a difference between levels')
  w
}, numeric(ncol(design)))
dimnames(contrasts) <- list(colnames(design), contrast_names)

# --- the method --------------------------------------------------------------------------------------------------------
txi <- list(counts = counts[, keep, drop = FALSE], length = len[, keep, drop = FALSE], countsFromAbundance = 'no')
fit <- de_fit(txi, data.frame(condition, row.names = data$Sample_ID), design, contrasts, args$adjust, alpha, lfc, block = if (!is.null(args$block)) data[[args$block]])
results <- do.call(rbind, lapply(contrast_names, function(name) {
  t <- fit$tables[[name]]
  data.frame(contrast = name, t[1:6], significant = !is.na(t$padj) & t$padj < alpha, t[-(1:6)], check.names = FALSE)
}))

# --- outputs -----------------------------------------------------------------------------------------------------------
for (path in c(args$results, args$volcano, args$record)) dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
if (unname(tools::md5sum(args$object)) != object_md5) fail(args$object, ': changed while the analysis ran; nothing written')
write.table(results, args$results, sep = '\t', quote = FALSE, row.names = FALSE, na = '')
pdf(args$volcano, width = 7, height = 6)
for (name in contrast_names) {
  t <- results[results$contrast == name, ]
  plot(t$log2FC, -log10(t$pvalue), pch = 20, col = ifelse(t$significant, 'firebrick', 'grey50'), xlab = 'log2 fold change', ylab = '-log10 p-value',
       main = sprintf('%s (%s): %d of %d genes at %s adjusted p < %s', name, args$method, sum(t$significant), sum(!is.na(t$pvalue)), args$adjust, alpha))
  if (lfc > 0) abline(v = c(-lfc, lfc), lty = 2, col = 'grey70')
}
invisible(dev.off())
record <- list(model = args$name, arguments = args[setdiff(names(args), IO)],
               input = list(object = args$object, md5 = object_md5, modality = 'gene', lengths = "layers['length'], as stored"),
               samples = list(used = I(data$Sample_ID), excluded = I(excluded), removed_by_subset = I(setdiff(ids[!ids %in% excluded], data$Sample_ID)),
                              per_level = as.list(table(condition))),
               design = list(formula = args$formula, columns = I(colnames(design)), terms = I(term_of), covariates = I(roles$covariates), continuous = I(roles$continuous), batch = I(roles$batch),
                             pairs = args$pairs, block = args$block),
               contrasts = I(contrast_names), genes = list(in_object = nrow(counts), tested = fit$tested,
                                                           significant = as.list(tapply(results$significant, factor(results$contrast, contrast_names), sum))),
               method = fit$record, testing = list(family = 'the tested genes of one contrast', adjust = args$adjust, alpha = alpha, lfc = lfc),
               engine = lapply(as.list(engine), function(p) list(path = p, md5 = unname(tools::md5sum(p)))),
               versions = c(list(R = R.version.string), sapply(fit$packages, function(p) as.character(packageVersion(p)), simplify = FALSE)))
writeLines(toJSON(record, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = 'null'), args$record)
