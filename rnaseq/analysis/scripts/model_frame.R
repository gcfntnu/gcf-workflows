# A model's samples, design and contrasts (docs/models.md), and the overdispersion of Salmon's draws, shared by rnaseq's DE
# and DTU frames (de.R, dtu.R): source it after fail(), common/scripts/engine_args.R and model_samples.R.

# `args` holds the model's keys as the frame read them, `sheet` the modality's sample sheet (read_modality).
model_design <- function(args, sheet) {
  # --- samples ----------------------------------------------------------------------------------------------------------
  roles <- list(condition = args$condition, covariates = as_list(args$covariates), continuous = as_list(args$continuous), batch = as_list(args$batch),
                pairs = args$pairs, block = args$block)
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
  used <- unique(data[[args$condition]])
  if (!args$ref_level %in% used) fail('--ref_level=', args$ref_level, " has no samples of '", args$condition, "' after --subset and --exclude")
  if (length(used) < 2) fail("'", args$condition, "' has fewer than two levels after --subset and --exclude")
  condition <- factor(data[[args$condition]], levels = c(args$ref_level, sort(setdiff(used, args$ref_level), method = 'radix')))
  if (!is.null(args$pairs)) {
    one <- names(which(tapply(as.character(condition), data[[args$pairs]], function(x) length(unique(x))) < 2))
    if (length(one)) fail("--pairs=", args$pairs, ': units with one level of the condition only (leave their samples out with --exclude): ', paste(one, collapse = ', '))
  }

  # --- design: ~ 0 + condition + covariates + continuous + batch + pairs; factors of the sheet's text, continuous as numbers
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

  # --- contrasts: expressions over the condition's levels, by default every level against ref_level ---------------------
  lv <- setNames(lapply(seq_len(nlevels(condition)), function(i) replace(numeric(ncol(design)), i, 1)), levels(condition))
  contrast_names <- if (is.null(args$contrasts)) paste(levels(condition)[-1], '-', args$ref_level) else as_list(args$contrasts)
  contrasts <- if (is.null(args$contrasts)) vapply(seq_len(nlevels(condition))[-1], function(i) lv[[i]] - lv[[1]], numeric(ncol(design))) else  # by level index
    vapply(contrast_names, function(x) {
    w <- tryCatch(eval(str2lang(x), lv, baseenv()), error = function(e) fail('--contrasts: ', x, ': ', conditionMessage(e), " (names: levels of '", args$condition, "')"))
    if (!is.numeric(w) || all(w == 0) || abs(sum(w)) > 1e-8) fail('--contrasts: ', x, ': not a difference between levels')
    w
  }, numeric(ncol(design)))
  dimnames(contrasts) <- list(colnames(design), contrast_names)
  list(data = data, keep = chosen$keep, excluded = chosen$excluded, roles = roles, condition = condition, design = design, term_of = term_of,
       contrasts = contrasts, contrast_names = contrast_names)
}

# The overdispersion of Salmon's Gibbs draws in the model's own folders <quant>/<Sample_ID> (edgeR::catchSalmon), by transcript
# of `counts` (the object's transcript X, all samples; `keep` the model's columns); stops unless the folders hold draws and
# the object's quantification. Returns the overdispersion and its record.
salmon_overdispersion <- function(quant, samples, counts, keep) {
  folders <- file.path(quant, samples)
  for (f in folders) if (!isTRUE(tryCatch(jsonlite::fromJSON(file.path(f, 'aux_info', 'meta_info.json'))$num_bootstraps > 0, error = function(e) FALSE)) ||
                         !file.exists(file.path(f, 'aux_info', 'bootstrap', 'bootstraps.gz')))
    fail(f, ': no Gibbs draws (num_bootstraps in aux_info/meta_info.json, aux_info/bootstrap/bootstraps.gz); the overdispersion needs them')
  catch <- edgeR::catchSalmon(folders, verbose = FALSE)
  if (anyDuplicated(rownames(catch$counts)) || !setequal(rownames(catch$counts), rownames(counts))) fail(quant, ": the Salmon folders' transcripts are not the object's")
  differ <- rownames(counts)[rowSums(catch$counts[rownames(counts), , drop = FALSE] != counts[, keep, drop = FALSE]) > 0]
  if (length(differ)) fail(quant, ": the Salmon folders' counts differ from the object's transcript X for ", length(differ), ' transcripts (',
                           paste(head(differ, 3), collapse = ', '), '): not the quantification the object holds')
  overdispersion <- setNames(catch$annotation[rownames(counts), 'Overdispersion'], rownames(counts))
  list(overdispersion = overdispersion,
       record = list(folders = I(folders), reader = 'edgeR::catchSalmon', resampling = unique(catch$resample.type), prior = catch$overdispersion.prior,
                     overdispersion = as.list(setNames(quantile(overdispersion, c(0, 0.5, 0.9, 1), names = FALSE), c('min', 'median', 'q90', 'max')))))
}
