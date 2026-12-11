# What R reads from an AnnData (.h5ad) or MuData (.h5mu) file, as JSON, for common/.tests/anndata_r.py (#604).
# Per object (the file itself for .h5ad, keyed "h5ad", each modality in the file's order for .h5mu): the identities, each
# obs and var column with its R class, and X and the layers (whether R holds each as a sparse matrix, its element type,
# and its values as a dense row-major matrix), the tables in uns with their columns, and the other entries of uns, the
# records. An .h5ad is read with anndataR::read_h5ad, a modality with read_h5mu_modality of common/scripts/read_h5mu.R.
# For an .h5mu the output is {mod: the modalities, obs_names, obs, uns_tables, uns_records: the file-level obs and uns,
# read with read_h5mu_shared of common/scripts/read_h5mu.R}. A record is a plain R list ({class: list, items}) or anything
# else with its R class and, if atomic, all its values, never unboxed: R has no scalars, and the comparison sees a Python
# scalar's length-one vector as R holds it. A data frame inside a record stays a data frame (its class, no values).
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
# the other entries of uns, each as a record
record <- function(x) if (identical(class(x), 'list')) list(class = jsonlite::unbox('list'), items = lapply(x, record)) else
  list(class = jsonlite::unbox(class(x)[1]), values = if (is.atomic(x)) x)
uns_records <- function(uns) lapply(Filter(Negate(is.data.frame), if (is.null(uns)) list() else uns), record)
object_read <- function(a) list(obs_names = a$obs_names, var_names = a$var_names, obs = columns(a$obs), var = columns(a$var),
                                 X = matrix_read(a$X), layers = lapply(a$layers, matrix_read), uns_tables = uns_tables(a$uns),
                                 uns_records = uns_records(a$uns))
if (grepl('\\.h5mu$', args[2])) {
  modalities <- rhdf5::h5readAttributes(args[2], 'mod')[['mod-order']]
  shared <- read_h5mu_shared(args[2])
  read <- list(mod = lapply(setNames(modalities, modalities), function(modality) object_read(read_h5mu_modality(args[2], modality))),
               obs_names = shared$obs_names, obs = columns(shared$obs), uns_tables = uns_tables(shared$uns), uns_records = uns_records(shared$uns))
} else {
  read <- list(h5ad = object_read(anndataR::read_h5ad(args[2], as = 'InMemoryAnnData')))
}
jsonlite::write_json(read, args[3], na = 'null', digits = NA, matrix = 'rowmajor')
