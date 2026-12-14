# A modality and a model's samples, for rnaseq's analysis engines (de.R, explore.R): source it after fail() and
# common/scripts/read_h5mu.R and engine_args.R.

# mod['gene'] or mod['transcript'] of the MuData file (rnaseq/docs/anndata-contract.md): estimated counts and effective
# lengths, as stored, features × samples; the sample sheet as text, with the names as written; the feature table.
read_modality <- function(path, modality) {
  if (!file.exists(path)) fail(path, ': no such file')
  gene <- tryCatch(read_h5mu_modality(path, modality), error = function(e) fail(path, ': ', conditionMessage(e)))
  ids <- as.character(gene$obs_names)
  counts <- t(as.matrix(gene$X))
  if (is.null(gene$layers[['length']])) fail(path, ": mod['", modality, "'] has no layers['length']")
  len <- t(as.matrix(gene$layers[['length']]))
  dimnames(counts) <- dimnames(len) <- list(as.character(gene$var_names), ids)
  sheet <- data.frame(lapply(gene$obs, as.character), check.names = FALSE)
  names(sheet) <- gsub('%25', '%', gsub('%2F', '/', names(gene$obs), fixed = TRUE), fixed = TRUE)
  sheet$Sample_ID <- ids
  list(counts = counts, length = len, sheet = sheet, var = gene$var)
}

# The samples of a model (docs/models.md): `roles` maps condition, covariates, continuous, batch, pairs (and block) to
# sample-sheet columns, one role per column; `exclude` and `subset` as the model gives them; `extra` names other columns
# the model uses. Returns the used rows of the sheet, which samples they are and the excluded IDs.
select_samples <- function(sheet, roles, subset, exclude, extra = character()) {
  ids <- sheet$Sample_ID
  columns <- unlist(roles)
  if (length(absent <- setdiff(c(columns, extra), names(sheet)))) fail("not sample-sheet columns: ", paste(absent, collapse = ', '))
  if (anyDuplicated(columns)) fail('a column has one role: ', columns[duplicated(columns)][1], ' is named twice')
  excluded <- as_list(exclude)
  if (length(unknown <- setdiff(excluded, ids))) fail('--exclude: not samples of the object: ', paste(unknown, collapse = ', '))
  keep <- !ids %in% excluded
  if (!is.null(subset)) {
    typed <- data.frame(lapply(sheet, type.convert, as.is = TRUE), check.names = FALSE)
    for (v in c('Sample_ID', setdiff(columns, roles$continuous))) typed[[v]] <- sheet[[v]]  # factor columns compare as written ('00')
    chosen <- tryCatch(eval(parse(text = subset), typed, baseenv()), error = function(e) fail('--subset: ', conditionMessage(e)))
    if (!is.logical(chosen) || length(chosen) != length(ids) || anyNA(chosen)) fail('--subset=', subset, ': give TRUE or FALSE for every sample')
    keep <- keep & chosen
  }
  data <- sheet[keep, , drop = FALSE]
  for (v in unique(c(columns, extra))) if (any(data[[v]] %in% c('', 'NA'))) fail("'", v, "' has no value for ", paste(data$Sample_ID[data[[v]] %in% c('', 'NA')], collapse = ', '))
  for (v in roles$continuous) if (any(bad <- !is.finite(suppressWarnings(as.numeric(data[[v]])))))
    fail("--continuous=", v, ': not a number for ', paste(sprintf('%s (%s)', data$Sample_ID[bad], data[[v]][bad]), collapse = ', '))
  list(data = data, keep = keep, excluded = excluded)
}
