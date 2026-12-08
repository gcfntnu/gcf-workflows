# What R reads from an AnnData (.h5ad) or MuData (.h5mu) file, as JSON, for common/.tests/anndata_r.py (#604).
# Per object (the file itself for .h5ad, keyed "h5ad", each modality in the file's order for .h5mu): the identities, each
# obs and var column with its R class, and X and the layers (whether R holds each as a sparse matrix, its element type,
# and its values as a dense row-major matrix), and the tables in uns with their columns. An .h5ad is read with anndataR::read_h5ad, a modality with
# read_h5mu_modality of common/scripts/read_h5mu.R.
# Usage: Rscript dump_anndata.R <read_h5mu.R> <object.h5ad|object.h5mu> <output.json>
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
source(args[1])
columns <- function(df) lapply(df, function(v) list(class = jsonlite::unbox(class(v)[1]), values = if (is.factor(v)) as.character(v) else v))
matrix_read <- function(m) {
  sparse <- methods::is(m, 'sparseMatrix')
  list(sparse = jsonlite::unbox(sparse), type = jsonlite::unbox(typeof(if (sparse) m@x else m)), values = unname(as.matrix(m)))
}
# the tables (data frames) in uns, each as its columns
uns_tables <- function(uns) lapply(Filter(is.data.frame, if (is.null(uns)) list() else uns), columns)
object_read <- function(a) list(obs_names = a$obs_names, var_names = a$var_names, obs = columns(a$obs), var = columns(a$var),
                                 X = matrix_read(a$X), layers = lapply(a$layers, matrix_read), uns_tables = uns_tables(a$uns))
if (grepl('\\.h5mu$', args[2])) {
  modalities <- rhdf5::h5readAttributes(args[2], 'mod')[['mod-order']]
  read <- lapply(setNames(modalities, modalities), function(modality) object_read(read_h5mu_modality(args[2], modality)))
} else {
  read <- list(h5ad = object_read(anndataR::read_h5ad(args[2], as = 'InMemoryAnnData')))
}
jsonlite::write_json(read, args[3], na = 'null', digits = NA, matrix = 'rowmajor')
