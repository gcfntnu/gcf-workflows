#!/usr/bin/env Rscript
# Differential expression of a project's miRNAs for one statistical model (#564; smallrna/docs/differential-expression.md,
# docs/models.md). The model arrives as --<key>=<value> arguments, with no defaults here: the analysis entry
# (smallrna/analysis/de.smk) passes the model over de.defaults.yaml, and the script also runs without Snakemake.
#
# Inputs: a route's delivered miRNA counts (mir_counts.tsv: features by samples, fractional where the route divides
# reads) and features (mir_features.tsv), and the sample sheet (sample_info.tsv, with Sample_ID). Only features that can
# be counted in the matrix are tested (counted_in == 'all'): an arm feature's zeros there are not measurements. The
# library size is a sample's column sum of the counted miRNA matrix, before filtering.
#
# Model: limma-voom (voomLmFit) on ~ 0 + condition + covariates (or the formula's other terms), so contrasts are
# expressions over the condition's levels; by default every level against ref_level. Design variables are the sheet's
# text, so each is a factor; a slope is written in the formula, as.numeric(age). block: a fixed term when every
# block holds several levels of the condition (pairs), voomLmFit(block=) when every block holds one (repeated samples of
# a subject); a design that mixes the two stops. lfc > 0 tests with TREAT.
#
# Outputs: --results (every contrast, a `contrast` column), --volcano (PDF, a page per contrast), --record (JSON: the
# arguments, inputs, samples, design, block handling, features, library sizes, normalization factors, package versions).
#
# Every flag must be exactly one of this script's, as --<key>=<value>; anything else stops with a message.
suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(jsonlite)
})

IO <- c('name', 'counts', 'features', 'samples', 'results', 'volcano', 'record')
MODEL <- c('condition', 'ref_level', 'contrasts', 'covariates', 'block', 'formula', 'subset', 'exclude', 'method',
           'normalization', 'filter', 'min_count', 'min_samples', 'alpha', 'adjust', 'lfc')
REQUIRED <- c(IO, 'condition', 'ref_level', 'method', 'normalization', 'filter', 'alpha', 'adjust', 'lfc')
METHODS <- c('limma-voom')
NORMALIZATIONS <- c(tmm = 'TMM', tmmwsp = 'TMMwsp', rle = 'RLE', upperquartile = 'upperquartile', libsize = 'none', none = 'none')
FILTERS <- c('filterByExpr', 'counts', 'none')
ADJUST <- c('BH', 'BY', 'holm', 'hochberg', 'hommel', 'bonferroni', 'none')

fail <- function(...) {
  message('de.R: ', ...)
  quit(save = 'no', status = 1)
}
fail_all <- function(problems) if (length(problems)) fail(paste(problems, collapse = '\n  '))

read_args <- function(argv) {
  if (length(argv) == 1 && argv %in% c('-h', '--help')) {
    cat('Usage: de.R', paste0('--', IO, '=...'), paste0('[--', MODEL, '=...]'), '\nSee smallrna/docs/differential-expression.md\n')
    quit(save = 'no', status = 0)
  }
  args <- list()
  problems <- character()
  for (a in argv) {
    m <- regmatches(a, regexec('^--([A-Za-z][A-Za-z0-9_]*)=(.*)$', a, perl = TRUE))[[1]]
    if (length(m) == 0) {
      problems <- c(problems, sprintf("'%s' is not --<key>=<value>", a))
    } else if (!m[2] %in% c(IO, MODEL)) {
      problems <- c(problems, sprintf('unknown flag --%s (flags: %s)', m[2], paste(c(IO, MODEL), collapse = ', ')))
    } else if (!is.null(args[[m[2]]])) {
      problems <- c(problems, sprintf('--%s is given twice', m[2]))
    } else if (m[3] == '') {
      problems <- c(problems, sprintf('--%s has an empty value: leave the flag out instead', m[2]))
    } else {
      args[[m[2]]] <- m[3]
    }
  }
  missing <- setdiff(REQUIRED, names(args))
  if (length(missing)) problems <- c(problems, sprintf('missing --%s', paste(missing, collapse = ', --')))
  fail_all(problems)
  args
}

as_list <- function(value) if (is.null(value) || value == '') character() else strsplit(value, ',', fixed = TRUE)[[1]]

number <- function(key, lower, upper = Inf, integer = FALSE, open = FALSE) {
  # the value of a numeric flag, or NA with a problem added to `problems`
  value <- suppressWarnings(as.numeric(args[[key]]))
  ok <- length(value) == 1 && is.finite(value) && value >= lower && value <= upper && (!integer || value == round(value)) &&
    (!open || (value > lower && value < upper))
  if (!ok) {
    problems <<- c(problems, sprintf('--%s=%s must be a finite number%s', key, args[[key]],
                                     if (open) sprintf(' between %s and %s', lower, upper)
                                     else if (integer) sprintf(', a whole number of at least %s', lower)
                                     else sprintf(' of at least %s', lower)))
    return(NA_real_)
  }
  value
}

args <- read_args(commandArgs(trailingOnly = TRUE))
engine_path <- normalizePath(sub('^--file=', '', grep('^--file=', commandArgs(trailingOnly = FALSE), value = TRUE)[1]))

# --- the model's values ---------------------------------------------------------------------------------------------
problems <- character()
if (!args$method %in% METHODS) problems <- c(problems, sprintf('--method=%s: this engine fits %s', args$method, paste(METHODS, collapse = ', ')))
if (!args$normalization %in% names(NORMALIZATIONS))
  problems <- c(problems, sprintf('--normalization=%s must be one of %s', args$normalization, paste(names(NORMALIZATIONS), collapse = ', ')))
if (!args$filter %in% FILTERS) problems <- c(problems, sprintf('--filter=%s must be one of %s', args$filter, paste(FILTERS, collapse = ', ')))
if (!args$adjust %in% ADJUST) problems <- c(problems, sprintf('--adjust=%s must be one of %s', args$adjust, paste(ADJUST, collapse = ', ')))
alpha <- number('alpha', 0, 1, open = TRUE)
lfc <- number('lfc', 0)
if (identical(args$filter, 'counts')) {
  for (key in c('min_count', 'min_samples')) if (is.null(args[[key]])) problems <- c(problems, sprintf('--filter=counts needs --%s', key))
  if (!is.null(args$min_count)) min_count <- number('min_count', 0)
  if (!is.null(args$min_samples)) min_samples <- number('min_samples', 1, integer = TRUE)
} else {
  for (key in c('min_count', 'min_samples')) if (!is.null(args[[key]])) problems <- c(problems, sprintf('--%s is used only with --filter=counts', key))
}
if (!is.null(args$formula) && length(as_list(args$covariates)))
  problems <- c(problems, '--formula replaces --covariates: give one of them')
fail_all(problems)

# --- inputs ---------------------------------------------------------------------------------------------------------
read_tsv <- function(path) {
  if (!file.exists(path)) fail(path, ': no such file')
  # the workflow's tables are written by pandas: a field holding a quote, tab or line break is quoted, quotes doubled
  read.delim(path, colClasses = 'character', check.names = FALSE, quote = '"', comment.char = '', na.strings = character())
}
sheet <- read_tsv(args$samples)
if (!'Sample_ID' %in% names(sheet)) fail(args$samples, ': no Sample_ID column')
if (anyDuplicated(sheet$Sample_ID)) fail(args$samples, ': Sample_ID ', sheet$Sample_ID[anyDuplicated(sheet$Sample_ID)], ' is there twice')
counts_text <- read_tsv(args$counts)
twice <- c(names(counts_text)[duplicated(names(counts_text))], counts_text[[1]][duplicated(counts_text[[1]])])
if (length(twice)) fail(args$counts, ': ', paste(unique(twice), collapse = ', '), ' there twice')
counts <- matrix(suppressWarnings(as.numeric(as.matrix(counts_text[-1]))), nrow = nrow(counts_text),
                 dimnames = list(counts_text[[1]], names(counts_text)[-1]))
if (any(!is.finite(counts)) || any(counts < 0)) fail(args$counts, ': counts must be finite numbers, 0 or more')
features <- read_tsv(args$features)
if (!all(c('mirna_id', 'counted_in') %in% names(features))) fail(args$features, ': needs mirna_id and counted_in columns')
not_in_sheet <- setdiff(colnames(counts), sheet$Sample_ID)
if (length(not_in_sheet)) fail('samples of ', args$counts, ' not in ', args$samples, ': ', paste(not_in_sheet, collapse = ', '))
# a sample in the sheet that the route did not count is left out (the MuData contract) and recorded
sheet_ids <- sheet$Sample_ID
not_in_input <- setdiff(sheet_ids, colnames(counts))
levels_all <- unique(sheet[[args$condition]])
full_sheet <- sheet
sheet <- sheet[sheet$Sample_ID %in% colnames(counts), , drop = FALSE]
unknown <- setdiff(rownames(counts), features$mirna_id)
if (length(unknown)) fail(args$counts, ': features not in ', args$features, ': ', paste(head(unknown, 5), collapse = ', '))

# --- samples --------------------------------------------------------------------------------------------------------
covariates <- as_list(args$covariates)
named <- c(condition = args$condition, block = args$block, setNames(covariates, rep('covariates', length(covariates))))
formula <- NULL
if (!is.null(args$formula)) {
  formula <- tryCatch(as.formula(args$formula), error = function(e) fail('--formula=', args$formula, ': ', conditionMessage(e)))
  if (length(formula) != 2) fail('--formula=', args$formula, ': a formula has no left-hand side here, such as ~ batch + treatment')
  # forms this engine cannot represent faithfully stop rather than being changed
  if ('.' %in% all.vars(formula)) fail('--formula=', args$formula, ": '.' is not supported: name the variables")
  labels <- attr(terms(formula), 'term.labels')
  terms_parsed <- lapply(labels, str2lang)
  # a term's function, namespace dropped: stats::offset(x) is offset, (1 | subject) is |, treatment:visit is :
  head_of <- function(e) if (!is.call(e)) '' else if (is.call(e[[1]]) && as.character(e[[1]][[1]]) %in% c('::', ':::')) as.character(e[[1]][[3]]) else as.character(e[[1]])[1]
  heads <- vapply(terms_parsed, head_of, '')
  if (any(heads %in% c('|', '||'))) fail('--formula=', args$formula, ': random-effect terms are not supported; use --block')
  if (!is.null(attr(terms(formula), 'offset')) || 'offset' %in% heads) fail('--formula=', args$formula, ': offset() is not supported')
  term_vars <- lapply(labels, function(label) all.vars(as.formula(paste('~', label))))
  plain <- vapply(terms_parsed, function(e) is.name(e) && identical(as.character(e), args$condition), TRUE)
  for (i in seq_along(labels)) {
    if (args$condition %in% term_vars[[i]] && length(term_vars[[i]]) > 1)
      fail(sprintf("--formula=%s: the term '%s' combines the condition with another variable, so a contrast between its levels would be ambiguous", args$formula, labels[i]))
    if (identical(term_vars[[i]], args$condition) && !plain[i])
      fail(sprintf("--formula=%s: the term '%s' transforms the condition; the condition is always a factor of its levels", args$formula, labels[i]))
  }
  if (!any(plain))
    fail(sprintf("--formula=%s: the formula must contain the condition '%s' as a term of its own", args$formula, args$condition))
  named <- c(named, setNames(all.vars(formula), rep('formula', length(all.vars(formula)))))
}
absent <- named[!named %in% names(sheet)]
if (length(absent)) fail_all(sprintf("--%s: '%s' is not a sample-sheet column", names(absent), absent))
if (!is.null(args$block) && args$block == args$condition) fail('--block cannot be the condition')
if (args$condition %in% covariates) fail('--covariates cannot hold the condition')

# --subset sees the sheet with R's inferred column types (trusted R code); IDs, levels and blocks stay text
# (types are inferred over the whole sheet, so leaving out uncounted samples does not change them)
typed <- full_sheet
typed[] <- lapply(full_sheet, function(x) type.convert(x, as.is = TRUE))
typed <- typed[full_sheet$Sample_ID %in% sheet$Sample_ID, , drop = FALSE]
typed$Sample_ID <- sheet$Sample_ID
typed[[args$condition]] <- sheet[[args$condition]]
if (!is.null(args$block)) typed[[args$block]] <- sheet[[args$block]]
keep <- rep(TRUE, nrow(sheet))
excluded <- as_list(args$exclude)
missing_ids <- setdiff(excluded, sheet_ids)
if (length(missing_ids)) fail('--exclude: not in the sample sheet: ', paste(missing_ids, collapse = ', '))
keep <- keep & !sheet$Sample_ID %in% excluded
subset_out <- character()
if (!is.null(args$subset)) {
  chosen <- tryCatch(eval(parse(text = args$subset), envir = typed, enclos = baseenv()),
                     error = function(e) fail('--subset=', args$subset, ': ', conditionMessage(e)))
  if (!is.logical(chosen) || length(chosen) != nrow(sheet) || anyNA(chosen))
    fail('--subset=', args$subset, ': must give TRUE or FALSE for every sample')
  subset_out <- sheet$Sample_ID[keep & !chosen]
  keep <- keep & chosen
}
# The design is built from the sheet as written: every variable is text, so R makes a factor of it, and a slope is
# written in the formula (as.numeric(age)), which then converts the text, not factor codes.
data <- sheet[keep, , drop = FALSE]
ids <- sheet$Sample_ID[keep]
levels_kept <- unique(data[[args$condition]])
left_out <- 'in the counts after --subset and --exclude'
if (!args$ref_level %in% levels_all)
  fail(sprintf("--ref_level=%s is not a value of '%s' (%s)", args$ref_level, args$condition, paste(sort(levels_all), collapse = ', ')))
if (!args$ref_level %in% levels_kept) fail(sprintf('--ref_level=%s has no samples %s', args$ref_level, left_out))
if (length(levels_kept) < 2) fail(sprintf("'%s' has fewer than two levels %s", args$condition, left_out))
if (any(data[[args$condition]] == ''))
  fail(sprintf("'%s' has no value for %s: leave them out with --exclude or --subset", args$condition,
               paste(ids[data[[args$condition]] == ''], collapse = ', ')))
condition <- factor(data[[args$condition]], levels = c(args$ref_level, sort(setdiff(levels_kept, args$ref_level), method = 'radix')))

# --- design ---------------------------------------------------------------------------------------------------------
rest <- covariates
if (!is.null(formula)) rest <- labels[!plain]
block_handling <- 'none'
block <- NULL
if (!is.null(args$block)) {
  per_block <- tapply(as.character(condition), data[[args$block]], function(x) length(unique(x)))
  if (all(per_block > 1)) {
    block_handling <- 'fixed term'
    rest <- c(rest, sprintf('`%s`', args$block))
    data[[args$block]] <- factor(data[[args$block]])
  } else if (all(per_block == 1)) {
    block_handling <- 'duplicateCorrelation'
    block <- data[[args$block]]
  } else {
    fail(sprintf("--block=%s: %d blocks hold several levels of '%s' and %d hold one; a design that mixes pairs with between-block comparisons is not decided yet",
                 args$block, sum(per_block > 1), args$condition, sum(per_block == 1)))
  }
}
design_variables <- unique(c(covariates, if (!is.null(formula)) all.vars(formula), args$block))
for (v in setdiff(design_variables, args$condition)) {
  if (anyNA(data[[v]]) || any(data[[v]] == '', na.rm = TRUE))
    fail(sprintf("'%s' has no value for %s", v, paste(ids[is.na(data[[v]]) | data[[v]] %in% ''], collapse = ', ')))
}
rest_terms <- vapply(rest, function(x) if (grepl('^`', x) || !x %in% names(data)) x else sprintf('`%s`', x), '')
condition_var <- tail(make.unique(c(names(data), '.condition')), 1)  # a name no sample-sheet column has
data[[condition_var]] <- condition
design_formula <- as.formula(paste(sprintf('~ 0 + `%s`', condition_var), paste(c('', rest_terms), collapse = ' + ')))
# no sample may leave the design silently: a value the formula cannot use (as.numeric('abc'), 'NA') stops the job
design_warnings <- character()
frame <- tryCatch(withCallingHandlers(model.frame(design_formula, data = data, na.action = na.pass),
                                      warning = function(w) { design_warnings <<- c(design_warnings, conditionMessage(w)); invokeRestart('muffleWarning') }),
                  error = function(e) fail('the design: ', conditionMessage(e)))
incomplete <- !complete.cases(frame)
if (any(incomplete))
  fail(sprintf('the design has no usable value for %s (%s)', paste(ids[incomplete], collapse = ', '),
               paste(unique(c(design_warnings, 'a missing value')), collapse = '; ')))
if (length(design_warnings)) fail('the design: ', paste(unique(design_warnings), collapse = '; '))
design <- tryCatch(model.matrix(attr(frame, 'terms'), data = frame), error = function(e) fail('the design: ', conditionMessage(e)))
if (nrow(design) != length(ids)) fail(sprintf('the design has %d rows for %d samples', nrow(design), length(ids)))
not_finite <- !apply(is.finite(design), 1, all)
if (any(not_finite)) fail('the design has a value that is not finite for ', paste(ids[not_finite], collapse = ', '))
# The condition's columns are found by their term, not by name, and every coefficient gets an internal name: a level
# such as batchb2 can then share its name with a covariate's column without either being tested in the other's place.
condition_columns <- which(attr(design, 'assign') == 1)
if (length(condition_columns) != nlevels(condition)) fail('the design: the condition does not have a column per level')
column_labels <- colnames(design)
column_labels[condition_columns] <- levels(condition)
colnames(design) <- sprintf('coef%d', seq_len(ncol(design)))
not_estimable <- nonEstimable(design)
if (!is.null(not_estimable))
  fail('the design cannot be estimated: ', paste(column_labels[match(not_estimable, colnames(design))], collapse = ', '), ' depend on other columns')
if (nrow(design) <= ncol(design)) fail(sprintf('the design has %d columns for %d samples: no residual degrees of freedom', ncol(design), nrow(design)))

# --- contrasts ------------------------------------------------------------------------------------------------------
level_weight <- function(i) replace(numeric(ncol(design)), condition_columns[i], 1)  # level i's coefficient
if (is.null(args$contrasts)) {
  contrast_names <- paste(levels(condition)[-1], '-', args$ref_level)
  weights <- lapply(seq_len(nlevels(condition))[-1], function(i) level_weight(i) - level_weight(1))
} else {
  contrast_names <- as_list(args$contrasts)
  # a contrast names levels as R names; a level that is not one (CTRL/G1, 2-weeks) can only be the default contrasts'
  used <- unique(unlist(lapply(contrast_names, function(x)
    tryCatch(all.vars(parse(text = x)), error = function(e) fail('--contrasts: ', x, ': ', conditionMessage(e))))))
  gone <- setdiff(used, levels(condition))
  if (length(gone)) {
    unnamed <- levels(condition)[make.names(levels(condition)) != levels(condition)]
    fail_all(c(sprintf('--contrasts: %s %s', gone, ifelse(gone %in% levels_all, sprintf('has no samples %s', left_out),
                                                           sprintf("is not a level of '%s'", args$condition))),
               if (length(unnamed)) sprintf('(the levels %s are not R names, so a contrast cannot name them)', paste(unnamed, collapse = ', '))))
  }
  if (anyDuplicated(contrast_names)) fail('--contrasts: ', contrast_names[anyDuplicated(contrast_names)], ' is there twice')
  # each contrast is evaluated with only the levels bound, each to its own coefficient (as makeContrasts does)
  levels_env <- new.env(parent = baseenv())
  for (i in seq_len(nlevels(condition))) if (make.names(levels(condition)[i]) == levels(condition)[i]) assign(levels(condition)[i], level_weight(i), envir = levels_env)
  weights <- lapply(contrast_names, function(x) {
    w <- tryCatch(eval(parse(text = x)[[1]], levels_env), error = function(e) fail('--contrasts: ', x, ': ', conditionMessage(e)))
    if (!is.numeric(w) || length(w) != ncol(design) || any(!is.finite(w)) || all(w == 0))
      fail('--contrasts: ', x, ': not a weighted combination of levels')
    if (abs(sum(w)) > 1e-8) fail(sprintf('--contrasts: %s: not a difference between levels (its weights sum to %g)', x, sum(w)))
    w
  })
}
contrast_matrix <- matrix(unlist(weights), nrow = ncol(design), dimnames = list(colnames(design), contrast_names))

# --- counts, filter, normalization, fit -----------------------------------------------------------------------------
countable <- features$mirna_id[features$counted_in == 'all']
tested <- counts[rownames(counts) %in% countable, ids, drop = FALSE]
library_size <- colSums(counts[, ids, drop = FALSE])
if (any(library_size <= 0)) fail('samples without miRNA counts: ', paste(ids[library_size <= 0], collapse = ', '))
y <- DGEList(counts = tested, lib.size = library_size)
kept <- switch(args$filter,
               filterByExpr = filterByExpr(y, design = design),
               counts = rowSums(y$counts >= min_count) >= min_samples,
               none = rep(TRUE, nrow(y)))
y <- y[kept, , keep.lib.sizes = TRUE]
if (nrow(y) < 2) fail(sprintf('%d features pass --filter=%s; at least two are needed', nrow(y), args$filter))
normalize <- if (exists('normLibSizes', envir = asNamespace('edgeR'), inherits = FALSE)) edgeR::normLibSizes else edgeR::calcNormFactors
y <- normalize(y, method = NORMALIZATIONS[[args$normalization]])
if (any(!is.finite(y$samples$norm.factors))) fail('--normalization=', args$normalization, ' gives factors that are not finite')
voom_from <- if (exists('voomLmFit', envir = asNamespace('limma'), inherits = FALSE)) 'limma' else 'edgeR'
voom_lm_fit <- getExportedValue(voom_from, 'voomLmFit')
fit <- voom_lm_fit(y, design = design, block = block, plot = FALSE)
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- if (lfc > 0) treat(fit2, lfc = lfc) else eBayes(fit2)
tables <- lapply(contrast_names, function(name) {
  top <- if (lfc > 0) topTreat(fit2, coef = name, number = Inf, adjust.method = args$adjust, sort.by = 'p')
         else topTable(fit2, coef = name, number = Inf, adjust.method = args$adjust, sort.by = 'p')
  data.frame(contrast = name, mirna_id = rownames(top), logFC = top$logFC, AveExpr = top$AveExpr, t = top$t,
             P.Value = top$P.Value, adj.P.Val = top$adj.P.Val, significant = top$adj.P.Val < alpha, check.names = FALSE)
})
results <- do.call(rbind, tables)

# --- outputs --------------------------------------------------------------------------------------------------------
for (path in c(args$results, args$volcano, args$record)) dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
write.table(results, args$results, sep = '\t', quote = FALSE, row.names = FALSE)
pdf(args$volcano, width = 7, height = 6)
for (table in tables) {
  plot(table$logFC, -log10(table$P.Value), pch = 20, col = ifelse(table$significant, 'firebrick', 'grey50'),
       xlab = 'log2 fold change', ylab = '-log10 p-value',
       main = sprintf('%s: %d of %d at %s %s < %s', table$contrast[1], sum(table$significant), nrow(table), args$adjust, 'adjusted p', alpha))
  abline(v = c(-lfc, lfc), lty = if (lfc > 0) 2 else 0, col = 'grey70')
}
invisible(dev.off())
record <- list(
  model = args$name, arguments = args[setdiff(names(args), IO)],
  inputs = lapply(list(counts = args$counts, features = args$features, samples = args$samples),  # as given, as read (links resolved), and the content
                 function(path) list(path = path, resolved = normalizePath(path), md5 = unname(tools::md5sum(path)))),
  samples = list(used = I(ids), not_in_input = I(not_in_input), excluded = I(excluded), removed_by_subset = I(subset_out),
                 per_level = as.list(table(as.character(condition))[levels(condition)])),
  design = list(formula = paste(deparse(design_formula), collapse = ' '), columns = I(column_labels), block = args$block, block_handling = block_handling,
                consensus_correlation = if (!is.null(fit$correlation)) fit$correlation else NULL),
  contrasts = I(contrast_names),
  features = list(in_table = nrow(counts), countable = nrow(tested), tested = nrow(y),
                  significant = as.list(setNames(vapply(tables, function(t) sum(t$significant), 0L), contrast_names))),
  library_size = list(definition = 'column sums of the counted miRNA matrix, before filtering', values = as.list(library_size)),
  norm_factors = as.list(setNames(y$samples$norm.factors, ids)),
  engine = list(path = engine_path, md5 = unname(tools::md5sum(engine_path))),
  versions = list(R = R.version.string, edgeR = as.character(packageVersion('edgeR')), limma = as.character(packageVersion('limma')),
                  voomLmFit = voom_from))
writeLines(toJSON(record, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = 'null'), args$record)
