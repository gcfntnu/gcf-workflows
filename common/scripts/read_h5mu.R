# Read a MuData file (.h5mu) in R (#604): source this file, then
#   adata <- read_h5mu_modality(path, 'mirna')    # one modality, an anndataR InMemoryAnnData
#   shared <- read_h5mu_shared(path)              # the file-level obs, obs_names and uns
# Needs anndataR and rhdf5, as in the `r-analysis` image of docker.config. The installed anndataR decides how (#740):
# - 1.4.0 and later read a modality as read_h5ad(path, group = 'mod/<modality>') and the file level with read_elem,
#   read-only; they refuse a MuData file's root as an AnnData.
# - Earlier versions read only the root of a file, which serves the file level. A modality's group is opened with rhdf5
#   and read through anndataR's HDF5 backend: read_h5ad's own conversion would close the group as if it were a file.
#   This path is tested with 1.2.3; 1.4.0 rejects the open group.
# smallrna/.tests/test_smallrna_mudata_r.py tests both against mudata's reader.
# adata$as_SingleCellExperiment() converts the result; that conversion makes column names syntactic (`Project ID`
# becomes `Project.ID`), so a name as written is in names(adata$obs).
anndatar_reads_groups <- function() utils::packageVersion('anndataR') >= '1.4.0'

read_h5mu_modality <- function(path, modality) {
  if (anndatar_reads_groups())
    return(anndataR::read_h5ad(path, as = 'InMemoryAnnData', mode = 'r', group = paste0('mod/', modality)))
  file <- rhdf5::H5Fopen(path, flags = 'H5F_ACC_RDONLY', native = FALSE)
  on.exit(rhdf5::H5Fclose(file))
  group <- rhdf5::H5Gopen(file, paste0('mod/', modality))
  on.exit(rhdf5::H5Gclose(group), add = TRUE, after = FALSE)
  # anndataR cannot tell that an open handle is read-only and warns about read/write mode; the file is opened read-only
  backend <- withCallingHandlers(anndataR::read_h5ad(group, as = 'HDF5AnnData', mode = 'r'),
                                 warning = function(w) if (grepl('read/write mode', conditionMessage(w))) invokeRestart('muffleWarning'))
  backend$as_InMemoryAnnData()
}

read_h5mu_shared <- function(path) {
  if (anndatar_reads_groups()) {
    obs <- anndataR::read_elem(path, 'obs')
    return(list(obs = obs, obs_names = rownames(obs), uns = anndataR::read_elem(path, 'uns')))
  }
  root <- anndataR::read_h5ad(path, as = 'HDF5AnnData', mode = 'r')
  on.exit(root$close())
  list(obs = root$obs, obs_names = root$obs_names, uns = root$uns)
}
