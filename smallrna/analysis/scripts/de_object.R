# The small-RNA adapter of the DE engine (#564, #658): what de.R fits, read from the miRNA modality of a route's MuData
# object (smallrna/docs/anndata-contract.md) with read_h5mu_modality (common/scripts/read_h5mu.R, sourced first).
#   counts:   X, the default rule's raw counts, as features by samples, for every feature that can have counts
#             (counted_in not 'none'), as exprs/mir_counts.tsv holds them; fractional where the route divides reads
#   features: mirna_id and counted_in of those features
#   sheet:    Sample_ID (obs_names) and obs's columns, every value as its text
#   layer, route: the rule in X and the route, from the object's uns
de_object <- function(path) {
  if (!file.exists(path)) stop('no such file', call. = FALSE)
  mirna <- read_h5mu_modality(path, 'mirna')
  ids <- as.character(mirna$obs_names)
  features <- as.character(mirna$var_names)
  # anndata stores a text column with repeated values as categories, which R reads as a factor, and as.numeric() of a
  # factor gives its level codes: every column goes back to the sample sheet's text
  sheet <- data.frame(lapply(mirna$obs, as.character), check.names = FALSE, stringsAsFactors = FALSE)
  # the writer escapes '%' as %25 and '/' as %2F in column names (smallrna_mudata.encode_column_names); undone in reverse
  names(sheet) <- gsub('%25', '%', gsub('%2F', '/', names(mirna$obs), fixed = TRUE), fixed = TRUE)
  if ('Sample_ID' %in% names(sheet)) stop('obs has a Sample_ID column beside its sample names', call. = FALSE)
  sheet <- data.frame(Sample_ID = ids, sheet, check.names = FALSE, stringsAsFactors = FALSE)
  counted_in <- as.character(mirna$var$counted_in)
  if (!length(counted_in)) stop("mod['mirna'].var has no counted_in column", call. = FALSE)
  x <- t(as.matrix(mirna$X))
  dimnames(x) <- list(features, ids)
  countable <- counted_in != 'none'
  uns <- function(name) as.character(rhdf5::h5read(path, paste0('/uns/', name)))
  list(counts = x[countable, , drop = FALSE], features = data.frame(mirna_id = features[countable], counted_in = counted_in[countable]),
       sheet = sheet, layer = uns('mirna_default_layer'), route = uns('route'))
}
