"""The miRNA counts for the report's figures: the `mirna` modality of a small-RNA MuData object (#549), its X (the
default counting rule) with the object's sample table, or an AnnData file as it is."""


def read_mirna(path):
    import scanpy as sc
    if str(path).endswith('.h5mu'):
        import mudata
        mdata = mudata.read_h5mu(path)
        adata = mdata.mod['mirna'].copy()
        adata.obs = mdata.obs.loc[adata.obs_names].copy()
        return adata
    return sc.read(path)
