#!/usr/bin/env Rscript
# Differential transcript usage of a bulk RNA-seq project for one statistical model: whether the shares of a gene's
# transcripts differ between levels of the condition (rnaseq/docs/differential-usage.md, docs/models.md). The frame:
# arguments, the transcript modality of the MuData file (estimated counts, as stored), samples, design and contrasts
# (model_frame.R, shared with de.R); for limma-diffsplice and edger-diffsplice the overdispersion of Salmon's Gibbs draws in
# the model's own sample folders; then the method, a file of its own (dtu_limma.R, dtu_edger.R, dtu_saturn.R) defining
# dtu_fit(); then the tables, the figures and the record.
# The model arrives as --<key>=<value> arguments with no defaults here (rnaseq/analysis/dtu.smk passes the model over
# dtu.defaults.yaml); every flag must be exactly one of these.
suppressPackageStartupMessages(library(jsonlite))

IO <- c('name', 'object', 'quant', 'transcripts', 'genes', 'figures', 'record')
MODEL <- c('dtu_method', 'condition', 'ref_level', 'contrasts', 'covariates', 'continuous', 'batch', 'pairs', 'block', 'formula', 'subset', 'exclude', 'alpha', 'adjust')
REQUIRED <- c('name', 'object', 'transcripts', 'figures', 'record', 'dtu_method', 'condition', 'ref_level', 'alpha', 'adjust')
METHODS <- c('limma-diffsplice' = 'dtu_limma.R', 'edger-diffsplice' = 'dtu_edger.R', saturn = 'dtu_saturn.R', 'limma-logodds' = 'dtu_logodds.R')
ADJUST <- c('BH', 'BY', 'holm', 'hochberg', 'hommel', 'bonferroni', 'none')
TOP <- 6  # genes per contrast whose transcript shares are drawn

fail <- function(...) { message('dtu.R: ', ...); quit(save = 'no', status = 1) }
here <- dirname(normalizePath(sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, '..', '..', '..', 'common', 'scripts', 'engine_args.R'))
args <- read_args(c(IO, MODEL), REQUIRED)
if (!args$dtu_method %in% names(METHODS)) fail('--dtu_method=', args$dtu_method, ' must be one of ', paste(names(METHODS), collapse = ', '))
draws <- args$dtu_method %in% c('limma-diffsplice', 'edger-diffsplice')  # they divide by the draws' overdispersion
gene_test <- args$dtu_method != 'saturn'
if (draws != !is.null(args$quant)) fail(if (draws) '--quant (the Salmon folders) is required' else '--quant is read', ' by limma-diffsplice and edger-diffsplice')
if (gene_test != !is.null(args$genes)) fail(if (gene_test) '--genes is required' else '--genes is written', ' by every method but saturn (it has no gene-level test)')
if (!args$adjust %in% ADJUST) fail('--adjust=', args$adjust, ' must be one of ', paste(ADJUST, collapse = ', '))
alpha <- suppressWarnings(as.numeric(args$alpha))
if (!isTRUE(alpha > 0 && alpha < 1)) fail('--alpha=', args$alpha, ' must be a number between 0 and 1')
if (!is.null(args$block) && args$dtu_method != 'limma-diffsplice') fail('--block (a correlation within units) is fitted by limma-diffsplice only, not by ', args$dtu_method)
if (!is.null(args$block) && !is.null(args$pairs)) fail('--pairs and --block in one model: give one of them')
for (key in c('covariates', 'continuous', 'batch', 'pairs')) if (!is.null(args$formula) && !is.null(args[[key]])) fail('--formula replaces --', key, ': give one of them')

engine <- c(frame = file.path(here, 'dtu.R'), method = file.path(here, METHODS[[args$dtu_method]]), samples = file.path(here, 'model_samples.R'),
            design = file.path(here, 'model_frame.R'),
            reader = normalizePath(file.path(here, '..', '..', '..', 'common', 'scripts', 'read_h5mu.R')),
            args = normalizePath(file.path(here, '..', '..', '..', 'common', 'scripts', 'engine_args.R')))
for (path in engine[c('reader', 'samples', 'design', 'method')]) source(path)

# --- input, samples, design, contrasts, the draws ------------------------------------------------------------------------
object_md5 <- unname(tools::md5sum(args$object))
input <- read_modality(args$object, 'transcript')
counts <- input$counts
ids <- input$sheet$Sample_ID
genes <- as.character(input$var$gene_id)  # var's rows are the counts' rows
if (length(genes) != nrow(counts) || anyNA(genes)) fail(args$object, ": mod['transcript'].var has no gene_id for every transcript")
invisible(list2env(model_design(args, input$sheet), environment()))  # data, keep, excluded, roles, condition, design, term_of, contrasts, contrast_names
od <- if (draws) salmon_overdispersion(args$quant, data$Sample_ID, counts, keep)

# --- the method ----------------------------------------------------------------------------------------------------------
warning_text <- if (args$dtu_method == 'limma-diffsplice')
  paste('limma-diffsplice called more false transcripts and genes than its adjusted p-values allow on simulated reads, also between',
        'replicates of one condition, where edger-diffsplice and saturn did not; use edger-diffsplice or saturn')
if (!is.null(warning_text)) message('dtu.R: warning: ', warning_text)
fit <- dtu_fit(counts[, keep, drop = FALSE], od$overdispersion, genes, design, contrasts, block = if (!is.null(args$block)) data[[args$block]])
if (!is.null(warning_text)) fit$record$warning <- warning_text
gene_of <- setNames(genes, rownames(counts))
table_of <- function(tables, id) do.call(rbind, lapply(contrast_names, function(name) {
  t <- tables[[name]]
  t$padj <- p.adjust(t$pvalue, args$adjust)
  t <- t[order(t$pvalue), ]
  first <- c(id, if (id == 'transcript_id') c('gene_id', 'usage_change'), 'statistic', 'pvalue', 'padj')
  if (id == 'transcript_id') t$gene_id <- gene_of[t$transcript_id]
  data.frame(contrast = name, t[first], significant = !is.na(t$padj) & t$padj < alpha, t[setdiff(names(t), first)], check.names = FALSE, row.names = NULL)
}))
transcripts <- table_of(fit$transcripts, 'transcript_id')
genes_table <- if (gene_test) table_of(fit$genes, 'gene_id')
tested <- unique(transcripts$transcript_id)
single <- setdiff(fit$filtered, tested)

# --- outputs: tables, figures (per contrast the changes, then the shares of the top genes' transcripts per sample), record --
for (path in c(args$transcripts, args$genes, args$figures, args$record)) dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
if (unname(tools::md5sum(args$object)) != object_md5) fail(args$object, ': changed while the analysis ran; nothing written')
write.table(transcripts, args$transcripts, sep = '\t', quote = FALSE, row.names = FALSE, na = '')
if (gene_test) write.table(genes_table, args$genes, sep = '\t', quote = FALSE, row.names = FALSE, na = '')
scaled <- counts[, keep, drop = FALSE] / input$length[, keep, drop = FALSE]  # shares as TPM's within a gene, of all its transcripts
share <- scaled[tested, , drop = FALSE] / pmax(rowsum(scaled, genes)[gene_of[tested], , drop = FALSE], .Machine$double.eps)
by_level <- order(condition)
pdf(args$figures, width = 9, height = 7)
for (name in contrast_names) {
  t <- transcripts[transcripts$contrast == name, ]
  plot(t$usage_change, -log10(t$pvalue), pch = 20, col = ifelse(t$significant, 'firebrick', 'grey50'), xlab = 'change in usage (record: usage_change)',
       ylab = '-log10 p-value', main = sprintf('%s (%s): %d of %d transcripts at %s adjusted p < %s', name, args$dtu_method, sum(t$significant), nrow(t), args$adjust, alpha))
  top <- if (gene_test) head(genes_table$gene_id[genes_table$contrast == name], TOP) else head(unique(t$gene_id), TOP)
  par(mfrow = c(2, 3), mar = c(6, 4, 3, 1))
  for (g in top) {
    s <- share[gene_of[rownames(share)] == g, by_level, drop = FALSE]
    s <- rbind(s, 'not tested' = pmax(1 - colSums(s), 0))  # the gene's transcripts the filter left out
    barplot(s, col = c(hcl.colors(nrow(s) - 1, 'Set 2'), 'grey85'), las = 2, cex.names = 0.7, ylab = 'share of the gene', main = g, border = NA,
            legend.text = rownames(s), args.legend = list(x = 'topright', cex = 0.6, bg = 'white'))
    mtext(paste(levels(condition), collapse = ' | '), side = 1, line = 5, cex = 0.6)
  }
  par(mfrow = c(1, 1))
}
invisible(dev.off())
per_contrast <- function(t) as.list(tapply(t$significant, factor(t$contrast, contrast_names), sum))
record <- list(model = args$name, arguments = args[setdiff(names(args), IO)],
               input = list(object = args$object, md5 = object_md5, modality = 'transcript', draws = od$record,
                            counts = if (draws) "divided by the overdispersion (edgeR User's Guide 2.20)" else 'as stored'),
               samples = list(used = I(data$Sample_ID), excluded = I(excluded), removed_by_subset = I(setdiff(ids[!ids %in% excluded], data$Sample_ID)),
                              per_level = as.list(table(condition))),
               design = list(formula = args$formula, columns = I(colnames(design)), terms = I(term_of), covariates = I(roles$covariates), continuous = I(roles$continuous),
                             batch = I(roles$batch), pairs = args$pairs, block = args$block),
               contrasts = I(contrast_names),
               transcripts = list(in_object = nrow(counts), left_out_by_filter = nrow(counts) - length(fit$filtered), left_out_single_in_gene = length(single),
                                  tested = length(tested), significant = per_contrast(transcripts)),
               genes = list(tested = length(unique(gene_of[tested])), significant = if (gene_test) per_contrast(genes_table)),
               method = fit$record,
               testing = list(transcripts = 'the tested transcripts of one contrast', genes = if (gene_test) 'the tested genes of one contrast', adjust = args$adjust, alpha = alpha),
               figures = sprintf("shares of each gene's transcripts per sample from counts / effective length (as TPM), of all its transcripts in the object (those not tested in grey); the %d top genes per contrast by %s", TOP,
                                 if (gene_test) "the gene-level p-value" else "their transcripts' smallest p-value"),
               engine = lapply(as.list(engine), function(p) list(path = p, md5 = unname(tools::md5sum(p)))),
               versions = c(list(R = R.version.string), sapply(fit$packages, function(p) as.character(packageVersion(p)), simplify = FALSE)))
writeLines(toJSON(record, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = 'null'), args$record)
