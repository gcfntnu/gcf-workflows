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
            design = file.path(here, 'model_frame.R'),
            reader = normalizePath(file.path(here, '..', '..', '..', 'common', 'scripts', 'read_h5mu.R')),
            args = normalizePath(file.path(here, '..', '..', '..', 'common', 'scripts', 'engine_args.R')))
for (path in engine[c('reader', 'samples', 'design', 'method')]) source(path)

# --- input: the model's modality, features × samples (model_samples.R) -------------------------------------------------
object_md5 <- unname(tools::md5sum(args$object))
input <- read_modality(args$object, args$feature)
counts <- input$counts
len <- input$length
sheet <- input$sheet
ids <- sheet$Sample_ID

# --- samples, design and contrasts (model_frame.R) ------------------------------------------------------------------------
invisible(list2env(model_design(args, sheet), environment()))  # data, keep, excluded, roles, condition, design, term_of, contrasts, contrast_names

# --- transcript level: the overdispersion of Salmon's draws in the model's own folders <quant>/<Sample_ID> ---------------
overdispersion <- source_of_draws <- NULL
if (draws) {
  od <- salmon_overdispersion(args$quant, data$Sample_ID, counts, keep)
  overdispersion <- od$overdispersion
  source_of_draws <- od$record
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
