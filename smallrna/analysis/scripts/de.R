#!/usr/bin/env Rscript
# Differential expression of a project's miRNAs, isomiRs or isomiR usage for one statistical model (#564, #566;
# smallrna/docs/differential-expression.md, docs/models.md). The model arrives as --<key>=<value> arguments, with no
# defaults here: the analysis entry (smallrna/analysis/de.smk) passes the model over de.defaults.yaml, and the script
# also runs without Snakemake.
#
# Input: a route's MuData object (--object, exprs/<route>.h5mu), read by the adapter de_object.R (#564): the miRNA
# counts of the default rule (features by samples, fractional where the route divides reads), the features' counted_in,
# and the samples with obs's columns as text. The library size is a sample's column sum of the counted miRNA matrix,
# before filtering, for every type. The isomir and usage types also read a representation of the same object
# (--representation, written by representation.py; smallrna/docs/analytical-representations.md).
#
# --type selects what is tested:
#   mirna:  the miRNAs that can be counted in the matrix (counted_in == 'all': an arm feature's zeros there are not
#           measurements), with limma-voom (voomLmFit) and normalization factors from --normalization;
#   isomir: the components of isomir_usage (each isomiR row) with limma-voom, with the library sizes and normalization
#           factors of the miRNA model on the same object and samples;
#   usage:  isomiR usage, #565's method: each component of a composition (--composition: isomir_usage or
#           canonical_usage) as its log odds against the rest of its parent, log2((y + 0.5) / (N - y + 0.5)) with N the
#           parent's total in the representation, fitted with lmFit and an eBayes prior trended on the mean binomial
#           information; a parent's p-value is Simes over its tested components, adjusted over the parents of a contrast.
# Design: ~ 0 + condition + covariates + continuous + batch + pairs (or the formula's other terms), so contrasts are
# expressions over the condition's levels; by default every level against ref_level. Design variables are the sheet's
# text, so each is a factor, except continuous's columns, which are numbers (a value that is not one stops). pairs: the
# unit as a fixed term, and every used unit must hold several levels of the condition. block: the correlation within
# units (usage also stops when the design leaves no residual degrees of freedom within or between blocks to estimate
# it from, or the estimate is not finite). pairs and block do not go together, a column has one role, and formula
# takes neither pairs, batch nor continuous (docs/models.md). lfc > 0 tests with TREAT (mirna and isomir only).
#
# Outputs: --results (every contrast, a `contrast` column: the tested features, or for usage the tested components),
# --parents (usage only: every parent of the composition), --volcano (PDF, a page per contrast), --record (JSON: the
# arguments, inputs, samples, design and its roles, features, library sizes, normalization factors, method, testing
# family, engine files and package versions). A usage model with fewer than two components to fit runs no tests and
# does not stop: --parents lists every parent with its status and no statistics, --results holds its header, each
# volcano page says no tests ran, and the record says why.
#
# Every flag must be exactly one of this script's, as --<key>=<value>; anything else stops with a message.
suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(jsonlite)
})

IO <- c('name', 'object', 'representation', 'results', 'parents', 'volcano', 'record')
MODEL <- c('type', 'composition', 'condition', 'ref_level', 'contrasts', 'covariates', 'continuous', 'batch', 'pairs', 'block', 'formula',
           'subset', 'exclude', 'method', 'normalization', 'filter', 'min_count', 'min_samples', 'alpha', 'adjust', 'lfc')
REQUIRED <- c('name', 'object', 'results', 'volcano', 'record', 'type', 'condition', 'ref_level', 'method', 'normalization',
              'filter', 'alpha', 'adjust', 'lfc')
TYPES <- c('mirna', 'isomir', 'usage')
# a usage model's compositions and the representation each reads (its uns['representation']); isomir reads isomir_usage
COMPOSITIONS <- c(isomir = 'isomir_usage', canonical = 'canonical_usage')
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
    cat('Usage: de.R --name=... --object=... [--representation=...] --results=... [--parents=...] --volcano=... --record=...',
        paste0('[--', MODEL, '=...]'), '\nSee smallrna/docs/differential-expression.md\n')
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
# the engine's files: this script, the small-RNA adapter and the object reader it calls (de.smk digests the same three)
engine_files <- c(de = engine_path, adapter = file.path(dirname(engine_path), 'de_object.R'),
                  reader = file.path(dirname(engine_path), '..', '..', '..', 'common', 'scripts', 'read_h5mu.R'))
engine_files <- vapply(engine_files, normalizePath, '')
source(engine_files[['reader']])
source(engine_files[['adapter']])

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
for (key in c('covariates', 'continuous', 'batch', 'pairs'))
  if (!is.null(args$formula) && !is.null(args[[key]])) problems <- c(problems, sprintf('--formula replaces --%s: give one of them', key))
if (!is.null(args$pairs) && !is.null(args$block)) problems <- c(problems, '--pairs and --block in one model: give one of them')
usage <- identical(args$type, 'usage')
if (!args$type %in% TYPES) {
  problems <- c(problems, sprintf('--type=%s must be one of %s', args$type, paste(TYPES, collapse = ', ')))
} else {
  if (usage && is.null(args$composition))
    problems <- c(problems, sprintf('--type=usage needs --composition (%s)', paste(names(COMPOSITIONS), collapse = ' or ')))
  if (usage && !is.null(args$composition) && !args$composition %in% names(COMPOSITIONS))
    problems <- c(problems, sprintf('--composition=%s must be one of %s', args$composition, paste(names(COMPOSITIONS), collapse = ', ')))
  if (!usage && !is.null(args$composition)) problems <- c(problems, sprintf('--composition is used only with --type=usage, not --type=%s', args$type))
  # the files of each type: a rule that passes another set has mixed up its inputs or outputs
  if (args$type == 'mirna' && !is.null(args$representation)) problems <- c(problems, '--representation is read only by --type=isomir and --type=usage')
  if (args$type != 'mirna' && is.null(args$representation)) problems <- c(problems, sprintf('--type=%s needs --representation', args$type))
  if (usage && is.null(args$parents)) problems <- c(problems, '--type=usage needs --parents')
  if (!usage && !is.null(args$parents)) problems <- c(problems, sprintf('--parents is written only by --type=usage, not --type=%s', args$type))
  if (usage && !is.na(lfc) && lfc > 0)
    problems <- c(problems, sprintf("--lfc=%s: TREAT is not implemented for usage models (limma's treat() takes no numeric trend for the prior); use --lfc=0", args$lfc))
}
fail_all(problems)

# --- input ----------------------------------------------------------------------------------------------------------
# The object holds the samples the route counted, one obs row each (the MuData contract): the sheet is theirs alone.
# read once, at the path the object has now (a link repointed during the run changes nothing), and by content: the
# results are written only if the file is still the one read
if (!file.exists(args$object)) fail(args$object, ': no such file')
object_file <- normalizePath(args$object)
object_md5 <- unname(tools::md5sum(object_file))
input <- tryCatch(de_object(object_file), error = function(e) fail(args$object, ': ', conditionMessage(e)))
counts <- input$counts
features <- input$features
sheet <- input$sheet
twice <- c(colnames(counts)[duplicated(colnames(counts))], rownames(counts)[duplicated(rownames(counts))])
if (length(twice)) fail(args$object, ': ', paste(unique(twice), collapse = ', '), ' there twice')
if (any(!is.finite(counts)) || any(counts < 0)) fail(args$object, ': counts must be finite numbers, 0 or more')
levels_all <- unique(sheet[[args$condition]])

# The representation (isomir, usage) is read the same way, and must be the one representation.py wrote from this object:
# the composition the type reads, built from the object's content (its MD5) on its default layer, over its samples in
# its order, and every component's parent among its parents. Its parents are the features the layer counts (counted_in
# 'all'; under all_forms also 'all_forms'), and their totals the object's counts in X, the layer: a representation
# edited or built otherwise would change a usage model's denominators.
representation <- NULL
if (!is.null(args$representation)) {
  if (!file.exists(args$representation)) fail(args$representation, ': no such file')
  representation_file <- normalizePath(args$representation)
  representation_md5 <- unname(tools::md5sum(representation_file))
  representation <- tryCatch(de_representation(representation_file), error = function(e) fail(args$representation, ': ', conditionMessage(e)))
  expected <- COMPOSITIONS[[if (usage) args$composition else 'isomir']]
  if (!identical(representation$name, expected))
    fail(sprintf('%s: it holds %s; --type=%s%s reads %s', args$representation, representation$name, args$type,
                 if (usage) paste0(' --composition=', args$composition) else '', expected))
  if (!identical(representation$source_md5, object_md5))
    fail(sprintf('%s: built from another object (MD5 %s) than %s (MD5 %s): build it again', args$representation,
                 representation$source_md5, args$object, object_md5))
  if (!identical(representation$source_layer, input$layer))
    fail(sprintf("%s: built on layer %s, not on the object's default layer %s", args$representation, representation$source_layer, input$layer))
  if (!identical(representation$samples, colnames(counts)))
    fail(args$representation, ": its samples are not the object's, in the object's order")
  twice <- c(rownames(representation$components)[duplicated(rownames(representation$components))],
             rownames(representation$parents)[duplicated(rownames(representation$parents))])
  if (length(twice)) fail(args$representation, ': ', paste(unique(twice), collapse = ', '), ' there twice')
  orphans <- setdiff(representation$parent, rownames(representation$parents))
  if (length(orphans)) fail(args$representation, ": components of parents that are not in mod['parents']: ", paste(head(orphans, 5), collapse = ', '))
  if (any(!is.finite(representation$components)) || any(representation$components < 0) ||
      any(!is.finite(representation$parents)) || any(representation$parents < 0))
    fail(args$representation, ': counts must be finite numbers, 0 or more')
  universe <- features$mirna_id[features$counted_in %in% c('all', if (identical(input$layer, 'all_forms')) 'all_forms')]
  absent <- setdiff(universe, rownames(representation$parents))
  if (length(absent))
    fail(args$representation, sprintf(": features layer %s counts that are not parents: ", input$layer), paste(head(absent, 5), collapse = ', '))
  extra <- setdiff(rownames(representation$parents), universe)
  if (length(extra))
    fail(args$representation, sprintf(': parents that are not features layer %s counts: ', input$layer), paste(head(extra, 5), collapse = ', '))
  layer_totals <- counts[rownames(representation$parents), , drop = FALSE]
  differ <- rowSums(abs(representation$parents - layer_totals) > 1e-6 + 1e-9 * abs(layer_totals)) > 0  # smallrna_mudata.close's tolerance
  if (any(differ))
    fail(args$representation, sprintf(": parent totals that are not the object's counts in layer %s: ", input$layer),
         paste(head(rownames(layer_totals)[differ], 5), collapse = ', '))
}

# --- samples --------------------------------------------------------------------------------------------------------
covariates <- as_list(args$covariates)
continuous <- as_list(args$continuous)
batch <- as_list(args$batch)
roles <- list(condition = args$condition, covariates = covariates, continuous = continuous, batch = batch, pairs = args$pairs, block = args$block)
named <- setNames(unlist(roles, use.names = FALSE), rep(names(roles), lengths(roles)))  # a column, by its role
if (anyDuplicated(named)) fail('a column has one role: ', named[duplicated(named)][1], ' is named twice')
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

# --subset sees the sheet with R's inferred column types (trusted R code), inferred over the object's samples; IDs,
# levels, covariates, pairs, batches and blocks stay text
typed <- sheet
typed[] <- lapply(sheet, function(x) type.convert(x, as.is = TRUE))
typed$Sample_ID <- sheet$Sample_ID
typed[[args$condition]] <- sheet[[args$condition]]
for (v in c(covariates, batch, args$pairs, args$block)) typed[[v]] <- sheet[[v]]
keep <- rep(TRUE, nrow(sheet))
excluded <- as_list(args$exclude)
missing_ids <- setdiff(excluded, sheet$Sample_ID)
if (length(missing_ids)) fail('--exclude: not samples of the object: ', paste(missing_ids, collapse = ', '))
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
rest <- if (is.null(formula)) c(covariates, continuous, batch, args$pairs) else labels[!plain]
design_variables <- unique(c(covariates, continuous, batch, args$pairs, if (!is.null(formula)) all.vars(formula), args$block))
for (v in setdiff(design_variables, args$condition)) {
  no_value <- is.na(data[[v]]) | data[[v]] %in% c('', if (v %in% c(covariates, continuous, batch, args$pairs, args$block)) 'NA')  # as rnaseq's roles
  if (any(no_value)) fail(sprintf("'%s' has no value for %s", v, paste(ids[no_value], collapse = ', ')))
}
for (v in continuous) {
  value <- suppressWarnings(as.numeric(data[[v]]))
  if (any(!is.finite(value)))
    fail(sprintf('--continuous=%s: not a number for %s', v, paste(sprintf('%s (%s)', ids[!is.finite(value)], data[[v]][!is.finite(value)]), collapse = ', ')))
  data[[v]] <- value
}
if (!is.null(args$pairs)) {
  per_unit <- tapply(as.character(condition), data[[args$pairs]], function(x) length(unique(x)))
  if (any(per_unit < 2))
    fail(sprintf("--pairs=%s: units with one level of '%s' only (leave their samples out with --exclude): %s", args$pairs, args$condition,
                 paste(names(per_unit)[per_unit < 2], collapse = ', ')))
}
block <- if (!is.null(args$block)) data[[args$block]]
rest_terms <- vapply(rest, function(x) if (!x %in% names(data)) x else sprintf('`%s`', x), '')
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

# --- library sizes and the filter -----------------------------------------------------------------------------------
countable <- features$mirna_id[features$counted_in == 'all']
tested <- counts[rownames(counts) %in% countable, ids, drop = FALSE]
library_size <- colSums(counts[, ids, drop = FALSE])
if (any(library_size <= 0)) fail('samples without miRNA counts: ', paste(ids[library_size <= 0], collapse = ', '))
# the model's filter on rows of counts of the used samples, with the miRNA library sizes (before any normalization)
keep_rows <- function(x) switch(args$filter,
                                filterByExpr = filterByExpr(DGEList(counts = x, lib.size = library_size), design = design),
                                counts = rowSums(x >= min_count) >= min_samples,
                                none = rep(TRUE, nrow(x)))
consensus_correlation <- NULL
no_tests <- NULL  # why a usage model ran no tests, if it ran none
voom_from <- if (exists('voomLmFit', envir = asNamespace('limma'), inherits = FALSE)) 'limma' else 'edgeR'

if (!usage) {
  # --- mirna and isomir: limma-voom ---------------------------------------------------------------------------------
  y <- DGEList(counts = tested, lib.size = library_size)
  y <- y[keep_rows(tested), , keep.lib.sizes = TRUE]
  if (nrow(y) < 2) fail(sprintf('%d %s pass --filter=%s; at least two are needed', nrow(y), if (args$type == 'mirna') 'features' else 'miRNAs (for the normalization)', args$filter))
  normalize <- if (exists('normLibSizes', envir = asNamespace('edgeR'), inherits = FALSE)) edgeR::normLibSizes else edgeR::calcNormFactors
  y <- normalize(y, method = NORMALIZATIONS[[args$normalization]])
  if (any(!is.finite(y$samples$norm.factors))) fail('--normalization=', args$normalization, ' gives factors that are not finite')
  mirna_tested <- nrow(y)
  norm_factors <- setNames(y$samples$norm.factors, ids)
  parent_of <- NULL
  if (args$type == 'isomir') {
    # the components with the miRNA model's library sizes and normalization factors, filtered with the sizes alone
    x <- representation$components[, ids, drop = FALSE]
    parent_of <- setNames(representation$parent, rownames(x))
    y <- DGEList(counts = x, lib.size = library_size)
    y <- y[keep_rows(x), , keep.lib.sizes = TRUE]
    if (nrow(y) < 2) fail(sprintf('%d components pass --filter=%s; at least two are needed', nrow(y), args$filter))
    y$samples$norm.factors <- unname(norm_factors)
  }
  voom_lm_fit <- getExportedValue(voom_from, 'voomLmFit')
  fit <- voom_lm_fit(y, design = design, block = block, plot = FALSE)
  consensus_correlation <- fit$correlation
  fit2 <- contrasts.fit(fit, contrast_matrix)
  fit2 <- if (lfc > 0) treat(fit2, lfc = lfc) else eBayes(fit2)
  tables <- lapply(contrast_names, function(name) {
    top <- if (lfc > 0) topTreat(fit2, coef = name, number = Inf, adjust.method = args$adjust, sort.by = 'p')
           else topTable(fit2, coef = name, number = Inf, adjust.method = args$adjust, sort.by = 'p')
    ids_of <- if (is.null(parent_of)) list(mirna_id = rownames(top)) else list(component = rownames(top), parent = unname(parent_of[rownames(top)]))
    data.frame(contrast = name, ids_of, logFC = top$logFC, AveExpr = top$AveExpr, t = top$t,
               P.Value = top$P.Value, adj.P.Val = top$adj.P.Val, significant = top$adj.P.Val < alpha, check.names = FALSE)
  })
  results <- do.call(rbind, tables)
  method <- if (args$type == 'mirna') 'limma-voom (voomLmFit) on the miRNA counts, normalization factors from --normalization'
            else 'limma-voom (voomLmFit) on the isomiR components, with the library sizes and normalization factors of the miRNA model on the same samples'
  family <- sprintf('the tested %s of one contrast', if (args$type == 'mirna') 'miRNAs' else 'components')
} else {
  # --- usage: #565's log odds, a parent's call by Simes over its components -----------------------------------------
  x <- representation$components[, ids, drop = FALSE]
  component_parent <- representation$parent
  totals <- representation$parents[, ids, drop = FALSE]
  parents_all <- rownames(totals)
  if (!is.null(block)) {
    # the correlation within blocks is estimated from the residuals within blocks against those between them: the
    # design must leave degrees of freedom of both (duplicateCorrelation gives NaN, or a 0 that estimates nothing)
    joint <- qr(cbind(design, model.matrix(~ 0 + factor(block))))$rank
    df_within <- nrow(design) - joint
    df_between <- joint - qr(design)$rank
    if (df_within < 1 || df_between < 1)
      fail(sprintf(paste("--block=%s: the correlation within blocks cannot be estimated: the design leaves %d residual degree%s of",
                         'freedom within blocks and %d between them, and needs at least 1 of each (%d of %d blocks hold more than',
                         'one used sample); leave --block out, or use more samples per block'),
                   args$block, df_within, if (df_within == 1) '' else 's', df_between, sum(table(block) > 1), length(unique(block))))
  }
  if (args$composition == 'isomir') {
    # the filter on the components, and reads in the used samples: a form seen only in samples left out is not one of
    # the analysis, whatever the filter (none included); a parent needs two kept components
    kept <- keep_rows(x) & rowSums(x) > 0
    n_kept <- tabulate(match(component_parent[kept], parents_all), length(parents_all))
    status <- ifelse(n_kept >= 2, 'tested', ifelse(n_kept == 1, 'not testable: one component kept', 'not testable: no component kept'))
    rows <- kept & component_parent %in% parents_all[n_kept >= 2]
  } else {
    # one test per parent, on its canonical component: the filter on the parent's total, and reads of each component
    # in a used sample. A parent that fails the filter has no component kept; one with reads of one component only, one.
    pick <- function(category) {
      at <- which(representation$component == category)[match(parents_all, component_parent[representation$component == category])]
      if (anyNA(at)) fail(args$representation, sprintf(': parents without a %s component: ', category), paste(head(parents_all[is.na(at)], 5), collapse = ', '))
      at
    }
    canonical_at <- pick('canonical')
    other_at <- pick('non_canonical')
    passes <- keep_rows(totals)
    both <- rowSums(x[canonical_at, , drop = FALSE]) > 0 & rowSums(x[other_at, , drop = FALSE]) > 0
    status <- ifelse(!passes, 'not testable: no component kept', ifelse(!both, 'not testable: one component kept', 'tested'))
    rows <- seq_len(nrow(x)) %in% canonical_at[status == 'tested']
  }
  names(status) <- parents_all
  Y <- x[rows, , drop = FALSE]
  P <- component_parent[rows]
  N <- totals[P, , drop = FALSE]  # the parent's total in the layer, never the kept components' sum
  components_fitted <- nrow(Y)
  if (components_fitted < 2) {
    # no testing family: the trended prior needs two rows. Every parent is listed with its status and no statistics,
    # the components table holds its header, and the record says why no tests ran.
    no_tests <- sprintf("%d component%s of %d parent%s passed --filter=%s and the composition's rules; the fit needs at least two",
                        components_fitted, if (components_fitted == 1) '' else 's', sum(status == 'tested'),
                        if (sum(status == 'tested') == 1) '' else 's', args$filter)
    message('de.R: no tests ran: ', no_tests)
    status[status == 'tested'] <- 'not tested: fewer than two components to fit'
    components_fitted <- 0L
    per_contrast <- lapply(contrast_names, function(name) list(
      components = data.frame(contrast = character(), component = character(), parent = character(), logFC = numeric(),
                              AveExpr = numeric(), t = numeric(), P.Value = numeric(), check.names = FALSE),
      parents = data.frame(contrast = name, parent = parents_all, status = unname(status), components_tested = 0L, P.Value = NA_real_,
                           adj.P.Val = NA_real_, significant = NA, top_component = NA_character_, top_logFC = NA_real_, check.names = FALSE)))
  } else {
    others <- pmax(N - Y, 0)  # the rest of the parent
    E <- log2((Y + 0.5) / (others + 0.5))
    info <- log2(Y * others / pmax(N, 1) + 0.5)  # the binomial information N p (1 - p); a sample without the parent's reads gives 0
    dimnames(E) <- dimnames(Y)
    if (!is.null(block)) {
      consensus_correlation <- duplicateCorrelation(E, design, block = block)$consensus.correlation
      if (!is.finite(consensus_correlation))
        fail(sprintf(paste('--block=%s: duplicateCorrelation gives a consensus correlation within blocks of %s, which lmFit cannot use',
                           '(the design leaves %d residual degree%s of freedom within blocks and %d between them); leave --block out,',
                           'or use more samples per block'),
                     args$block, format(consensus_correlation), df_within, if (df_within == 1) '' else 's', df_between))
      fit <- lmFit(E, design, block = block, correlation = consensus_correlation)
    } else {
      fit <- lmFit(E, design)
    }
    fit2 <- tryCatch(eBayes(contrasts.fit(fit, contrast_matrix), trend = rowMeans(info)),
                     error = function(e) fail('eBayes with the trended prior: ', conditionMessage(e)))
    simes <- function(p) { p <- sort(p); min(length(p) * p / seq_along(p)) }
    per_contrast <- lapply(contrast_names, function(name) {
      components <- data.frame(contrast = name, component = rownames(E), parent = P, logFC = unname(fit2$coefficients[, name]),
                               AveExpr = unname(fit2$Amean), t = unname(fit2$t[, name]), P.Value = unname(fit2$p.value[, name]), check.names = FALSE)
      groups <- split(seq_len(nrow(components)), factor(P, levels = unique(P)))
      p <- vapply(groups, function(i) simes(components$P.Value[i]), 0)
      top <- vapply(groups, function(i) i[which.min(components$P.Value[i])], 0L)  # the component with the smallest p-value
      adjusted <- p.adjust(p, method = args$adjust)
      at <- match(parents_all, names(groups))
      parents <- data.frame(contrast = name, parent = parents_all, status = unname(status),
                            components_tested = ifelse(is.na(at), 0L, lengths(groups)[at]), P.Value = unname(p[at]),
                            adj.P.Val = unname(adjusted[at]), significant = unname(adjusted[at] < alpha),
                            top_component = components$component[top[at]], top_logFC = components$logFC[top[at]], check.names = FALSE)
      list(components = components[order(components$P.Value), , drop = FALSE], parents = parents[order(parents$P.Value, na.last = TRUE), , drop = FALSE])
    })
  }
  component_tables <- lapply(per_contrast, `[[`, 'components')
  tables <- lapply(per_contrast, `[[`, 'parents')
  results <- do.call(rbind, component_tables)
  parents_table <- do.call(rbind, tables)
  method <- paste('per component, its log odds against the rest of its parent, log2((y + 0.5) / (N - y + 0.5)), with N the',
                  "parent's total in the representation (never re-summed from kept components); lmFit without precision weights;",
                  'eBayes with the prior variance trended on the row mean of log2(y (N - y) / max(N, 1) + 0.5) (#565)')
  family <- sprintf("the tested parents of one contrast: Simes over a parent's tested components, then %s over the parents", args$adjust)
}

# --- outputs --------------------------------------------------------------------------------------------------------
for (path in c(args$results, args$parents, args$volcano, args$record)) dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
if (unname(tools::md5sum(object_file)) != object_md5) fail(args$object, ': the object changed while the engine ran; nothing written')
if (!is.null(representation) && unname(tools::md5sum(representation_file)) != representation_md5)
  fail(args$representation, ': the representation changed while the engine ran; nothing written')
write.table(results, args$results, sep = '\t', quote = FALSE, row.names = FALSE)
if (usage) write.table(parents_table, args$parents, sep = '\t', quote = FALSE, row.names = FALSE)
pdf(args$volcano, width = 7, height = 6)
if (!usage) {
  for (table in tables) {
    plot(table$logFC, -log10(table$P.Value), pch = 20, col = ifelse(table$significant, 'firebrick', 'grey50'),
         xlab = 'log2 fold change', ylab = '-log10 p-value',
         main = sprintf('%s: %d of %d at %s %s < %s', table$contrast[1], sum(table$significant), nrow(table), args$adjust, 'adjusted p', alpha))
    abline(v = c(-lfc, lfc), lty = if (lfc > 0) 2 else 0, col = 'grey70')
  }
} else if (!is.null(no_tests)) {
  for (name in contrast_names) {
    plot.new()
    title(main = sprintf('%s: no tests ran', name))
    text(0.5, 0.5, paste(strwrap(no_tests, width = 60), collapse = '\n'), cex = 0.9)
  }
} else {
  for (i in seq_along(contrast_names)) {
    components <- component_tables[[i]]
    parents <- tables[[i]]
    called <- components$parent %in% parents$parent[parents$significant %in% TRUE]
    plot(components$logFC, -log10(components$P.Value), pch = 20, col = ifelse(called, 'firebrick', 'grey50'),
         xlab = 'log2 odds ratio of a component against the rest of its parent', ylab = '-log10 p-value (component)',
         main = sprintf('%s: %d of %d parents at %s adjusted p < %s', contrast_names[i], sum(parents$significant %in% TRUE),
                        sum(parents$status == 'tested'), args$adjust, alpha))
  }
}
invisible(dev.off())
input_record <- list(object = list(path = args$object, resolved = object_file, md5 = object_md5),  # as given, as read (links resolved), and the content
                     route = input$route, modality = 'mirna', layer = input$layer)
if (!is.null(representation))
  input_record$representation <- list(path = args$representation, resolved = representation_file, md5 = representation_md5,
                                      name = representation$name, source_md5 = representation$source_md5, layer = representation$source_layer)
features_record <- if (args$type == 'mirna') {
  list(in_table = nrow(counts), countable = nrow(tested), tested = nrow(y),
       significant = as.list(setNames(vapply(tables, function(t) sum(t$significant), 0L), contrast_names)))
} else if (args$type == 'isomir') {
  list(components = nrow(representation$components), tested = nrow(y),
       significant = as.list(setNames(vapply(tables, function(t) sum(t$significant), 0L), contrast_names)),
       mirna = list(in_table = nrow(counts), countable = nrow(tested), kept_for_normalization = mirna_tested))
} else {
  list(components = nrow(representation$components), parents = length(parents_all), components_tested = components_fitted,
       parents_tested = sum(status == 'tested'), parents_not_testable = as.list(table(status[status != 'tested'])),
       significant_parents = as.list(setNames(vapply(tables, function(t) sum(t$significant %in% TRUE), 0L), contrast_names)))
}
record <- list(
  model = args$name, type = args$type, composition = args$composition, arguments = args[setdiff(names(args), IO)],
  input = input_record,
  samples = list(used = I(ids), excluded = I(excluded), removed_by_subset = I(subset_out),
                 per_level = as.list(table(as.character(condition))[levels(condition)])),
  design = list(formula = paste(deparse(design_formula), collapse = ' '), columns = I(column_labels), covariates = I(covariates),
                continuous = I(continuous), batch = I(batch), pairs = args$pairs, block = args$block, consensus_correlation = consensus_correlation),
  contrasts = I(contrast_names),
  method = method,
  testing = c(list(family = family, adjust = args$adjust, alpha = alpha),
              if (usage) list(tests_ran = is.null(no_tests), no_tests_because = no_tests)),
  features = features_record,
  library_size = list(definition = 'column sums of the counted miRNA matrix, before filtering', values = as.list(library_size)),
  norm_factors = if (usage) "not used: a usage model's denominator is the parent's total" else as.list(norm_factors),
  engine = lapply(as.list(engine_files), function(path) list(path = path, md5 = unname(tools::md5sum(path)))),
  versions = list(R = R.version.string, edgeR = as.character(packageVersion('edgeR')), limma = as.character(packageVersion('limma')),
                  voomLmFit = voom_from))
if (!usage) record$composition <- NULL
writeLines(toJSON(record, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = 'null'), args$record)
