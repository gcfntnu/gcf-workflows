#!/usr/bin/env Rscript
# The transform of rnaseq's exploratory analysis for one exploration (rnaseq/docs/exploratory-analysis.md). The frame:
# arguments, the gene modality of the MuData file, the samples and the design of the roles; then the transform, a file of
# its own (explore_logcpm.R, explore_vst.R, explore_rlog.R) defining explore_transform(); then transformed.tsv (genes × samples),
# samples.tsv (the used samples, the role columns as written) and the record. The exploration arrives as --<key>=<value>
# arguments with no defaults here (explore.smk passes the model over explore.defaults.yaml); every flag must be one of these.
suppressPackageStartupMessages(library(jsonlite))

IO <- c('name', 'object', 'transformed', 'samples', 'record')
MODEL <- c('transform', 'condition', 'covariates', 'continuous', 'batch', 'pairs', 'subset', 'exclude', 'blind')
METHODS <- c(logcpm = 'explore_logcpm.R', vst = 'explore_vst.R', rlog = 'explore_rlog.R')

fail <- function(...) { message('explore.R: ', ...); quit(save = 'no', status = 1) }
here <- dirname(normalizePath(sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, '..', '..', '..', 'common', 'scripts', 'engine_args.R'))
args <- read_args(c(IO, MODEL), c(IO, 'transform', 'condition'))
if (!args$transform %in% names(METHODS)) fail('--transform=', args$transform, ' must be one of ', paste(names(METHODS), collapse = ', '))

engine <- c(frame = file.path(here, 'explore.R'), method = file.path(here, METHODS[[args$transform]]), samples = file.path(here, 'model_samples.R'),
            reader = normalizePath(file.path(here, '..', '..', '..', 'common', 'scripts', 'read_h5mu.R')),
            args = normalizePath(file.path(here, '..', '..', '..', 'common', 'scripts', 'engine_args.R')))
for (path in engine[c('reader', 'samples', 'method')]) source(path)

object_md5 <- unname(tools::md5sum(args$object))
input <- read_modality(args$object, 'gene')
roles <- list(condition = args$condition, covariates = as_list(args$covariates), continuous = as_list(args$continuous), batch = as_list(args$batch),
              pairs = args$pairs)
blind <- identical(args$blind, 'true')  # `all`, the first look: design ~ 1; the condition only labels the samples, a blank as '(blank)'
if (blind && !args$condition %in% names(input$sheet)) fail('not sample-sheet columns: ', args$condition)
chosen <- select_samples(input$sheet, if (blind) list() else roles, args$subset, args$exclude)
data <- chosen$data
if (blind) data[[args$condition]][is.na(data[[args$condition]]) | data[[args$condition]] %in% c('', 'NA')] <- '(blank)'
if (nrow(data) < 3) fail('fewer than three samples after --subset and --exclude')

# --- design of the roles: ~ condition + covariates + continuous + batch + pairs (a condition of one level is left out) ----
condition <- factor(data[[args$condition]])
terms <- if (blind) character() else c(if (nlevels(condition) > 1) args$condition, roles$covariates, roles$continuous, roles$batch, roles$pairs)
frame <- data.frame(row.names = data$Sample_ID)
frame[terms] <- lapply(terms, function(v) if (v %in% roles$continuous) as.numeric(data[[v]]) else factor(data[[v]]))
design <- model.matrix(as.formula(paste(c('~ 1', sprintf('`%s`', terms)), collapse = ' + ')), frame)
term_of <- c('(Intercept)', terms)[attr(design, 'assign') + 1]
rank <- qr(design)$rank
if (rank < ncol(design)) fail('the design cannot be estimated: ', paste(unique(term_of[qr(design)$pivot[-seq_len(rank)]]), collapse = ', '), ' confounded with earlier terms')
if (nrow(design) <= ncol(design)) fail('the design has ', ncol(design), ' columns for ', nrow(design), ' samples: no residual degrees of freedom')

# --- the transform and the outputs --------------------------------------------------------------------------------------
txi <- list(counts = input$counts[, chosen$keep, drop = FALSE], length = input$length[, chosen$keep, drop = FALSE], countsFromAbundance = 'no')
out <- explore_transform(txi, design)
for (path in c(args$transformed, args$samples, args$record)) dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
if (unname(tools::md5sum(args$object)) != object_md5) fail(args$object, ': changed while the analysis ran; nothing written')
names_of <- if (is.null(input$var[['gene_name']])) setNames(rep('', nrow(input$counts)), rownames(input$counts)) else setNames(as.character(input$var$gene_name), rownames(input$counts))
write.table(data.frame(gene_id = rownames(out$values), gene_name = names_of[rownames(out$values)], out$values, check.names = FALSE),
            args$transformed, sep = '\t', quote = FALSE, row.names = FALSE, na = '')
write.table(data[c('Sample_ID', unique(unlist(roles)))], args$samples, sep = '\t', quote = FALSE, row.names = FALSE)
record <- list(exploration = args$name, arguments = args[setdiff(names(args), IO)],
               input = list(object = args$object, md5 = object_md5, modality = 'gene', lengths = "layers['length'], as stored"),
               samples = list(used = I(data$Sample_ID), excluded = I(chosen$excluded), removed_by_subset = I(setdiff(input$sheet$Sample_ID[!input$sheet$Sample_ID %in% chosen$excluded], data$Sample_ID)),
                              per_level = as.list(table(condition))),
               design = list(columns = I(colnames(design)), terms = I(unique(term_of))),
               genes = list(in_object = nrow(input$counts), transformed = nrow(out$values)), transform = out$record,
               engine = lapply(as.list(engine), function(p) list(path = p, md5 = unname(tools::md5sum(p)))),
               versions = c(list(R = R.version.string), sapply(out$packages, function(p) as.character(packageVersion(p)), simplify = FALSE)))
writeLines(toJSON(record, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = 'null'), args$record)
