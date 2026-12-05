# What R reads from a MuData file, as JSON, for test_smallrna_mudata_r.py: per modality (in the file's order) the
# identities, each obs and var column with its R class, and X and the layers as dense row-major matrices.
# Usage: Rscript dump_h5mu.R <read_h5mu.R> <object.h5mu> <output.json>
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
source(args[1])
columns <- function(df) lapply(df, function(v) list(class = jsonlite::unbox(class(v)[1]), values = if (is.factor(v)) as.character(v) else v))
dense <- function(m) unname(as.matrix(m))
modalities <- rhdf5::h5readAttributes(args[2], 'mod')[['mod-order']]
read <- lapply(setNames(modalities, modalities), function(modality) {
  a <- read_h5mu_modality(args[2], modality)
  list(obs_names = a$obs_names, var_names = a$var_names, obs = columns(a$obs), var = columns(a$var),
       X = dense(a$X), layers = lapply(a$layers, dense))
})
jsonlite::write_json(read, args[3], na = 'null', digits = NA, matrix = 'rowmajor')
