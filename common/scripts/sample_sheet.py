"""The sample sheet (`sample_info.tsv`) as the workflows' objects carry it in `obs` (#605, #604): the rows of the observed
samples, in the order the caller gives, every value the sheet's text as written, the file columns left out.

Used by the small-RNA writer (smallrna/rules/quant/scripts/smallrna_mudata.py) and the bulk RNA-seq writer
(rnaseq/rules/quant/scripts/rnaseq_mudata.py). Each writer adds its own rules on top (small RNA's reserved columns);
this module reserves no column name. Errors are SampleSheetError, which a writer reports in its own words.
Needs pandas.
"""
import pandas as pd

# Sample sheet columns that describe files, not the design: not carried.
FILE_COLUMNS = ('R1', 'R2', 'paired_end')


class SampleSheetError(ValueError):
    pass


def read_sample_sheet(path, samples):
    """The sample sheet rows of `samples`, in that order, without its file columns (FILE_COLUMNS). Every value is the
    sheet's text as written (010 stays 010, NA stays NA, a gap is ''): no type is inferred, and an analysis that needs a
    number converts it (#604)."""
    sheet = pd.read_csv(path, sep='\t', index_col=0, dtype=str, keep_default_na=False)
    sheet.index.name = None
    if sheet.index.duplicated().any():
        raise SampleSheetError('{}: duplicate samples {}'.format(path, sorted(set(sheet.index[sheet.index.duplicated()]))))
    missing = [s for s in samples if s not in sheet.index]
    if missing:
        raise SampleSheetError('{}: no row for samples {}'.format(path, missing))
    return sheet.loc[list(samples)].drop(columns=[c for c in FILE_COLUMNS if c in sheet.columns])


def encode_column_names(frame, escape_index=False):
    """Escape HDF5 path separators in column names, in place: {safe name: original} of the changed ones, which a writer
    records as uns['obs_column_names']. With `escape_index` (the bulk writer), also anndata's reserved column name
    `_index`, as `%5Findex`; small RNA's DE reader undoes only `%2F` and `%25`, so its writer does not escape it."""
    changed = {name: name.replace('%', '%25').replace('/', '%2F') for name in frame.columns}
    if escape_index:
        changed = {name: '%5Findex' if safe == '_index' else safe for name, safe in changed.items()}
    changed = {safe: name for name, safe in changed.items() if safe != name}
    frame.rename(columns={name: safe for safe, name in changed.items()}, inplace=True)
    return changed


def text_errors(obs):
    """The columns of `obs` that do not hold the sample sheet as written (text, a gap an empty string), as messages; an
    object stores them as categoricals once written."""
    return ['obs[{!r}] must hold the sample sheet as written: text, a gap an empty string'.format(column)
            for column in obs.columns if not all(isinstance(v, str) for v in obs[column].astype(object))]
