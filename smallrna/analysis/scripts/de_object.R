# The small-RNA adapter of the DE engine (#564, #658): what de.R fits, read from the miRNA modality of a route's MuData
# object (smallrna/docs/anndata-contract.md) with read_h5mu_modality (common/scripts/read_h5mu.R, sourced first).
#   counts:   X, the default rule's raw counts, as features by samples, for every feature that can have counts
#             (counted_in not 'none'), as exprs/mir_counts.tsv holds them; fractional where the route divides reads
#   features: mirna_id and counted_in of those features
#   sheet:    Sample_ID (obs_names) and obs's columns, every value as its text
#   layer, route: the rule in X and the route, from the object's uns
# Production validates its objects (smallrna_mudata.validate); an object named with de_object may not have been, so the
# checks the fit depends on are repeated here.
de_object <- function(path) {
  if (!file.exists(path)) stop('no such file', call. = FALSE)
  mirna <- read_h5mu_modality(path, 'mirna')
  ids <- as.character(mirna$obs_names)
  features <- as.character(mirna$var_names)
  obs <- mirna$obs
  # the sample sheet's columns are text as written (#604): strings, or categories of strings once written. A column
  # stored as numbers or logicals has lost its text (01 and 1 alike), so the design could merge levels.
  typed <- names(obs)[!vapply(obs, function(x) is.character(x) || is.factor(x), TRUE)]
  if (length(typed)) stop("mod['mirna'].obs holds ", paste(typed, collapse = ', '), " as numbers or logicals, not as the ",
                          "sample sheet's text", call. = FALSE)
  # the shared obs is the object's sample table and each modality's obs a copy of it: a column changed or joined in one
  # of them only would fit another design than the object states
  root <- anndataR::read_h5ad(path, as = 'HDF5AnnData', mode = 'r')
  shared <- list(obs = root$obs, obs_names = root$obs_names)
  root$close()  # rhdf5 warns when it reads uns below with the file still open
  if (!identical(as.character(shared$obs_names), ids)) stop("the shared obs and mod['mirna'].obs name other samples", call. = FALSE)
  columns <- union(names(shared$obs), names(obs))
  differ <- columns[!vapply(columns, function(c) identical(as.character(shared$obs[[c]]), as.character(obs[[c]])), TRUE)]
  if (length(differ)) stop("the shared obs and mod['mirna'].obs differ in ", paste(differ, collapse = ', '), call. = FALSE)
  # anndata stores a text column with repeated values as categories, which R reads as a factor, and as.numeric() of a
  # factor gives its level codes: every column goes back to the sample sheet's text
  sheet <- data.frame(lapply(obs, as.character), check.names = FALSE, stringsAsFactors = FALSE)
  # the writer escapes '%' as %25 and '/' as %2F in column names (smallrna_mudata.encode_column_names); undone in reverse
  names(sheet) <- gsub('%25', '%', gsub('%2F', '/', names(obs), fixed = TRUE), fixed = TRUE)
  if ('Sample_ID' %in% names(sheet)) stop('obs has a Sample_ID column beside its sample names', call. = FALSE)
  sheet <- data.frame(Sample_ID = ids, sheet, check.names = FALSE, stringsAsFactors = FALSE)
  # [[ ]] matches the name exactly ($ would take counted_in_notes for counted_in)
  if (!'counted_in' %in% names(mirna$var)) stop("mod['mirna'].var has no counted_in column", call. = FALSE)
  counted_in <- as.character(mirna$var[['counted_in']])
  unknown <- setdiff(unique(counted_in), c('all', 'all_forms', 'none'))
  if (length(unknown)) stop("mod['mirna'].var's counted_in holds ", paste(unknown, collapse = ', '),
                            '; it takes all, all_forms or none', call. = FALSE)
  x <- t(as.matrix(mirna$X))
  dimnames(x) <- list(features, ids)
  countable <- counted_in != 'none'
  uns <- function(name) as.character(rhdf5::h5read(path, paste0('/uns/', name)))
  list(counts = x[countable, , drop = FALSE], features = data.frame(mirna_id = features[countable], counted_in = counted_in[countable]),
       sheet = sheet, layer = uns('mirna_default_layer'), route = uns('route'))
}
