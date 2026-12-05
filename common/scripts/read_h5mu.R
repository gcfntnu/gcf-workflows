# Read one modality of a MuData file (.h5mu) in R (#604): source this file, then
#   adata <- read_h5mu_modality(path, 'mirna')    # an anndataR InMemoryAnnData
# Needs anndataR and rhdf5, as in the `r-analysis` image of docker.config. anndataR 1.2.3 reads the root of a file, so
# the modality's group is opened with rhdf5 and read through anndataR's HDF5 backend: read_h5ad's own conversion would
# close the group as if it were a file. smallrna/.tests/test_smallrna_mudata_r.py tests it against mudata's reader.
# adata$as_SingleCellExperiment() converts the result; that conversion makes column names syntactic (`Project ID`
# becomes `Project.ID`), so a name as written is in names(adata$obs).
read_h5mu_modality <- function(path, modality) {
  file <- rhdf5::H5Fopen(path, flags = 'H5F_ACC_RDONLY', native = FALSE)
  on.exit(rhdf5::H5Fclose(file))
  group <- rhdf5::H5Gopen(file, paste0('mod/', modality))
  on.exit(rhdf5::H5Gclose(group), add = TRUE, after = FALSE)
  # anndataR cannot tell that an open handle is read-only and warns about read/write mode; the file is opened read-only
  backend <- withCallingHandlers(anndataR::read_h5ad(group, as = 'HDF5AnnData', mode = 'r'),
                                 warning = function(w) if (grepl('read/write mode', conditionMessage(w))) invokeRestart('muffleWarning'))
  backend$as_InMemoryAnnData()
}
