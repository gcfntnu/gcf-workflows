"""The miRNA counts for the report's figures: the `mirna` modality of a small-RNA MuData object (#549), its X (the
default counting rule) with its sample table (the object's, by the contract), read without the other modalities; or an
AnnData file as it is."""


def read_mirna(path):
    import scanpy as sc
    if str(path).endswith('.h5mu'):
        import mudata
        return mudata.read_h5ad(path, 'mirna')
    return sc.read(path)
