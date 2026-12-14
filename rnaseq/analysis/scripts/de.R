#!/usr/bin/env Rscript
# Differential expression of a bulk RNA-seq project for one statistical model, gene or transcript level
# (rnaseq/docs/differential-expression.md, docs/models.md). The frame: arguments, the gene or transcript modality of the
# MuData file (rnaseq/docs/anndata-contract.md: estimated counts and effective lengths, as stored), samples, design and
# contrasts; at transcript level for limma-voom and edger-qlf, the overdispersion of Salmon's Gibbs draws in the model's
# own sample folders (edgeR::catchSalmon); then the model's method, a file of its own (de_limma_voom.R, de_edger.R,
# de_deseq2.R) defining de_fit(); then the results table, the volcano and the record.
# The model arrives as --<key>=<value> arguments with no defaults here (rnaseq/analysis/de.smk passes the model over
# de.defaults.yaml); every flag must be exactly one of these.
suppressPackageStartupMessages(library(jsonlite))

IO <- c('name', 'object', 'quant', 'results', 'volcano', 'record')
MODEL <- c('method', 'feature', 'condition', 'ref_level', 'contrasts', 'covariates', 'continuous', 'batch', 'pairs', 'block', 'formula', 'subset', 'exclude', 'alpha', 'adjust', 'lfc')
REQUIRED <- c(setdiff(IO, 'quant'), 'method', 'feature', 'condition', 'ref_level', 'alpha', 'adjust', 'lfc')
METHODS <- c('limma-voom' = 'de_limma_voom.R', 'edger-qlf' = 'de_edger.R', deseq2 = 'de_deseq2.R')
ADJUST <- c('BH', 'BY', 'holm', 'hochberg', 'hommel', 'bonferroni', 'none')

fail <- function(...) { message('de.R: ', ...); quit(save = 'no', status = 1) }
here <- dirname(normalizePath(sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, '..', '..', '..', 'common', 'scripts', 'engine_args.R'))
args <- read_args(c(IO, MODEL), REQUIRED)
if (!args$method %in% names(METHODS)) fail('--method=', args$method, ' must be one of ', paste(names(METHODS), collapse = ', '))
if (!args$feature %in% c('gene', 'transcript')) fail('--feature=', args$feature, ' must be gene or transcript')
draws <- args$feature == 'transcript' && args$method != 'deseq2'  # limma-voom and edger-qlf divide by the draws' overdispersion
if (draws != !is.null(args$quant)) fail(if (draws) '--quant (the Salmon folders) is required' else '--quant is read', ' by transcript models of limma-voom and edger-qlf')
if (!args$adjust %in% ADJUST) fail('--adjust=', args$adjust, ' must be one of ', paste(ADJUST, collapse = ', '))
alpha <- suppressWarnings(as.numeric(args$alpha))
lfc <- suppressWarnings(as.numeric(args$lfc))
if (!isTRUE(alpha > 0 && alpha < 1)) fail('--alpha=', args$alpha, ' must be a number between 0 and 1')
if (!isTRUE(is.finite(lfc) && lfc >= 0)) fail('--lfc=', args$lfc, ' must be a finite number of at least 0')
if (!is.null(args$block) && args$method != 'limma-voom') fail('--block (a correlation within units) is fitted by limma-voom only, not by ', args$method)
if (!is.null(args$block) && !is.null(args$pairs)) fail('--pairs and --block in one model: give one of them')
for (key in c('covariates', 'continuous', 'batch', 'pairs')) if (!is.null(args$formula) && !is.null(args[[key]])) fail('--formula replaces --', key, ': give one of them')

engine <- c(frame = file.path(here, 'de.R'), method = file.path(here, METHODS[[args$method]]), samples = file.path(here, 'model_samples.R'),
            reader = normalizePath(file.path(here, '..', '..', '..', 'common', 'scripts', 'read_h5mu.R')),
            args = normalizePath(file.path(here, '..', '..', '..', 'common', 'scripts', 'engine_args.R')))
for (path in engine[c('reader', 'samples', 'method')]) source(path)

# --- input: the model's modality, features × samples (model_samples.R) -------------------------------------------------
object_md5 <- unname(tools::md5sum(args$object))
input <- read_modality(args$object, args$feature)
counts <- input$counts
len <- input$length
sheet <- input$sheet
ids <- sheet$Sample_ID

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
chosen <- select_samples(sheet, roles, args$subset, args$exclude, extra = all.vars(formula))
data <- chosen$data
keep <- chosen$keep
excluded <- chosen$excluded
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

# --- transcript level: the overdispersion of Salmon's draws in the model's own folders <quant>/<Sample_ID> ---------------
overdispersion <- source_of_draws <- NULL
if (draws) {
  folders <- file.path(args$quant, data$Sample_ID)
  for (f in folders) if (!isTRUE(tryCatch(fromJSON(file.path(f, 'aux_info', 'meta_info.json'))$num_bootstraps > 0, error = function(e) FALSE)) ||
                         !file.exists(file.path(f, 'aux_info', 'bootstrap', 'bootstraps.gz')))
    fail(f, ': no Gibbs draws (num_bootstraps in aux_info/meta_info.json, aux_info/bootstrap/bootstraps.gz); the overdispersion needs them')
  catch <- edgeR::catchSalmon(folders, verbose = FALSE)
  if (anyDuplicated(rownames(catch$counts)) || !setequal(rownames(catch$counts), rownames(counts))) fail(args$quant, ": the Salmon folders' transcripts are not the object's")
  differ <- rownames(counts)[rowSums(catch$counts[rownames(counts), , drop = FALSE] != counts[, keep, drop = FALSE]) > 0]
  if (length(differ)) fail(args$quant, ": the Salmon folders' counts differ from the object's transcript X for ", length(differ), ' transcripts (',
                           paste(head(differ, 3), collapse = ', '), '): not the quantification the object holds')
  overdispersion <- setNames(catch$annotation[rownames(counts), 'Overdispersion'], rownames(counts))
  source_of_draws <- list(folders = I(folders), reader = 'edgeR::catchSalmon', resampling = unique(catch$resample.type), prior = catch$overdispersion.prior,
                          overdispersion = as.list(setNames(quantile(overdispersion, c(0, 0.5, 0.9, 1), names = FALSE), c('min', 'median', 'q90', 'max'))))
}

# --- the method --------------------------------------------------------------------------------------------------------
warning_text <- if (args$feature == 'transcript' && args$method == 'deseq2')
  paste("deseq2 does not use Salmon's quantification uncertainty and has no expression filter: on simulated reads it called many low-count",
        'transcripts falsely, also between replicates of one condition, where limma-voom and edger-qlf on divided counts did not;',
        'use limma-voom or edger-qlf for transcript models')
if (!is.null(warning_text)) message('de.R: warning: ', warning_text)
txi <- list(counts = counts[, keep, drop = FALSE], length = len[, keep, drop = FALSE], countsFromAbundance = 'no', overdispersion = overdispersion)
fit <- de_fit(txi, data.frame(condition, row.names = data$Sample_ID), design, contrasts, args$adjust, alpha, lfc, block = if (!is.null(args$block)) data[[args$block]])
if (!is.null(warning_text)) fit$record$warning <- warning_text
results <- do.call(rbind, lapply(contrast_names, function(name) {
  t <- setNames(fit$tables[[name]], c(paste0(args$feature, '_id'), names(fit$tables[[name]])[-1]))
  if (args$feature == 'transcript') t <- data.frame(t[1], gene_id = input$var$gene_id[match(t[[1]], rownames(counts))], t[-1], check.names = FALSE)
  n <- 6 + (args$feature == 'transcript')
  data.frame(contrast = name, t[1:n], significant = !is.na(t$padj) & t$padj < alpha, t[-(1:n)], check.names = FALSE)
}))

# --- outputs -----------------------------------------------------------------------------------------------------------
for (path in c(args$results, args$volcano, args$record)) dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
if (unname(tools::md5sum(args$object)) != object_md5) fail(args$object, ': changed while the analysis ran; nothing written')
write.table(results, args$results, sep = '\t', quote = FALSE, row.names = FALSE, na = '')
pdf(args$volcano, width = 7, height = 6)
for (name in contrast_names) {
  t <- results[results$contrast == name, ]
  plot(t$log2FC, -log10(t$pvalue), pch = 20, col = ifelse(t$significant, 'firebrick', 'grey50'), xlab = 'log2 fold change', ylab = '-log10 p-value',
       main = sprintf('%s (%s): %d of %d %ss at %s adjusted p < %s', name, args$method, sum(t$significant), sum(!is.na(t$pvalue)), args$feature, args$adjust, alpha))
  if (lfc > 0) abline(v = c(-lfc, lfc), lty = 2, col = 'grey70')
}
invisible(dev.off())
record <- list(model = args$name, arguments = args[setdiff(names(args), IO)],
               input = list(object = args$object, md5 = object_md5, modality = args$feature, draws = source_of_draws,
                            lengths = if (draws) "not used (edgeR User's Guide 4.6.3: a DGEList of the divided counts)" else "layers['length'], as stored"),
               samples = list(used = I(data$Sample_ID), excluded = I(excluded), removed_by_subset = I(setdiff(ids[!ids %in% excluded], data$Sample_ID)),
                              per_level = as.list(table(condition))),
               design = list(formula = args$formula, columns = I(colnames(design)), terms = I(term_of), covariates = I(roles$covariates), continuous = I(roles$continuous), batch = I(roles$batch),
                             pairs = args$pairs, block = args$block),
               contrasts = I(contrast_names), features = list(in_object = nrow(counts), tested = fit$tested,
                                                              significant = as.list(tapply(results$significant, factor(results$contrast, contrast_names), sum))),
               method = fit$record, testing = list(family = paste0('the tested ', args$feature, 's of one contrast'), adjust = args$adjust, alpha = alpha, lfc = lfc),
               engine = lapply(as.list(engine), function(p) list(path = p, md5 = unname(tools::md5sum(p)))),
               versions = c(list(R = R.version.string), sapply(fit$packages, function(p) as.character(packageVersion(p)), simplify = FALSE)))
names(record)[names(record) == 'features'] <- paste0(args$feature, 's')  # genes or transcripts
writeLines(toJSON(record, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = 'null'), args$record)
