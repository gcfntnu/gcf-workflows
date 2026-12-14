# Bulk RNA-seq MuData contract (v0)

## Scope

Version 0 is a draft, before the contract's first release: fields can still change without a new version, and an
object written under an earlier draft is rebuilt from the retained inputs, not migrated (#605).

This contract defines the canonical object of a bulk RNA-seq quantification in `gcf-workflows`: a MuData file (`.h5mu`)
with a gene and a transcript modality over one sample table. It covers Salmon 2 (`quant.method: salmon2`, the default) and Salmon 1.x (`salmon`).
It follows the [small-RNA contract](../../smallrna/docs/anndata-contract.md) where the two kinds of object meet (the
sample table, `uns['reference']`, build then validate), and it is specific to the rnaseq workflow until a
repository-level contract exists (#548).

**Status.** The object is delivered: rule `salmon_mudata` builds and validates it, rule `salmon_export` writes the
delivered tables from it (section 8), and level 2 places both in `bfq/exprs/` (`<method>.h5mu`). The VST tables still come
from the tximport RDS. Scaled counts come next.

The object holds counts, abundances and effective lengths, the sample design and the features' annotation. Provenance
and QC are recorded outside it.

## The object

`quant/<method>/<method>.h5mu` (`quant/salmon2/salmon2.h5mu`), with the modalities `gene` and `transcript`.

| Part | Content |
| --- | --- |
| `obs` (shared, and the same in both modalities) | one row per `Sample_ID`: the sample sheet's design columns |
| `mod['gene']` | `X`: estimated counts per gene; `layers['abundance']`: TPM; `layers['length']`: effective length; `var`: gcfdb's gene table; all dense |
| `mod['transcript']` | `X`: estimated counts per transcript; `layers['abundance']`: TPM; `layers['length']`: effective length; `var`: gcfdb's transcript table; all dense |
| `uns` | contract, route, the counts mode, the reference |

## 1. Observations

- **One row per `Sample_ID` as written: the submitted item, quantified once.** Lanes and runs of a `Sample_ID` are
  merged before Salmon runs. Two submitted items from one source are two rows, never merged. `obs_names` are the
  workflow's sample IDs.
- **No sample sheet column name is reserved beyond `Sample_ID`.** Which column identifies an individual or the same
  material in another assay is to be a project-level declaration (#604); until then an analysis's model names it (#548).
- **The sample sheet is carried as written**, by the reading the small-RNA object uses
  ([common/scripts/sample_sheet.py](../../common/scripts/sample_sheet.py)): every value is the text of
  `sample_info.tsv` (`010` stays `010`, `NA` stays `NA`), a gap is an empty string, and no type is inferred. The file
  columns (`R1`, `R2`, `paired_end`) are left out. A `/` in a column name is written as `%2F` (`%` as `%25`);
  `uns['obs_column_names']` maps the written names back. Every quantified sample must have a row.
- **Order: the order of the project configuration's `samples:`** (the workflow's `SAMPLES`), as in `salmon_tximport`'s
  RDS and today's delivered tables.
- **No library totals are stored.** A sample's total is the row sum of `mod['gene'].X`.

## 2. Values

The transcript modality holds every sample's Salmon `quant.sf` as written. The gene values follow tximport's published
method (`summarizeToGene`, [Soneson et al. 2015](https://doi.org/10.12688/f1000research.7563.2)) with
`countsFromAbundance = "no"`, the original counts, recorded as `uns['counts_from_abundance']` `'no'`; the writer
computes them: counts and abundance equal tximport's exactly; lengths are equal where measured and agree to about 4e-15
relative where imputed (the order of summing in the means differs from R's).

- **`X`: estimated counts**, Salmon's `NumReads`: fractional, float64, never rounded.
- **`layers['abundance']`: TPM.**
- **`layers['length']`: effective length in bases**, per sample and feature, the input to an offset.
- **Genes:** `X` and `abundance` are the sums of the gene's transcripts; `length` is the abundance-weighted mean of
  their effective lengths. Where the gene's abundance is 0 in a sample, `length` is imputed over the object's samples,
  as tximport does: the geometric mean of the gene's lengths in the other samples, or, when the abundance is 0 in every
  sample, the mean over the gene's transcripts of their mean effective length. It is not a measurement; an analysis of a
  subset uses the lengths as stored ([differential expression](differential-expression.md)).

## 3. Features

- **Transcripts: every target Salmon quantified, zero-count ones included, in Salmon's target order.**
- **Genes: those with a quantified transcript, in code-point order of `gene_id`** (tximport's order under a byte
  collation; the host's locale does not change it).
- **`var` is gcfdb's table as written**, `transcripts.tsv` and `genes.tsv` under `REF_DIR/anno/`, every column as text,
  the ID column as the index. Only `mod['transcript'].var['gene_id']` is required; an analysis that needs another
  column checks for it itself.

## 4. `uns`

| Key | Content |
| --- | --- |
| `contract` | `name` (`rnaseq MuData`), `version` (`0`), `document` (this file) |
| `route` | the quantifier, `quant.method`: `salmon` or `salmon2` |
| `counts_from_abundance` | `no` |
| `reference` | `organism`, `genome_assembly` (e.g. `GRCh38`) and `gene_annotation` (e.g. `Ensembl 116`). With a project `ref_dir` `gene_annotation` is `ref_dir` and `genome_assembly` empty |
| `obs_column_names` | only when a sample sheet column name had a `/` or `%` |

## 5. Validation

`build` checks the object before it writes it; `validate` checks a written file. The rules
(`rnaseq_mudata.py check`):
- `uns['contract']` has this contract's name and version;
- each modality's `obs_names` equal the shared ones;
- every transcript's `gene_id` is a gene of the gene modality;
- the gene modality's `X` and `abundance` are the sums of its transcripts', to 1e-12 relative.

The build also stops, before the object exists, when the samples' targets differ (in name or order), a quantified
target has no gene in the transcript table, the quantification folders are not the workflow's samples in order, a
sample has no sample sheet row or a feature no row in its gcfdb table.

## 6. What is not in the object

- **Salmon's Gibbs draws** stay in Salmon's folders, `quant/<method>/<sample>/aux_info/bootstrap/bootstraps.gz`, a
  declared output of the map rule (`salmon2_map`, `salmon_map`); transcript-level differential expression reads them
  there ([transcript level](differential-expression.md#transcript-level)). The tximport RDS of rule `salmon_tximport`
  also holds them, aligned with the transcript modality by position.
- **Scaled counts** (`lengthScaledTPM`, `scaledTPM`, `dtuScaledTPM`) come as a function, not as layers.
- Transformed values, model offsets, normalization factors and quality summaries belong to the analysis or to QC.

## 7. Build

Rule `salmon_mudata` runs [rnaseq_mudata.py](../rules/quant/scripts/rnaseq_mudata.py) `build` in the `scanpy` image,
in one step, on every sample's `quant.sf`, gcfdb's `transcripts.tsv` and `genes.tsv`, and the sample sheet. No
importer runs.

## 8. Export and reading in R

Rule `salmon_export` (`rnaseq_mudata.py export`) writes the delivered tables to `quant/<method>/export/`:
`gene_counts`, `gene_tpm`, `gene_lengths`, `transcript_counts` and `transcript_tpm` (`X`, `abundance` and `length` of a
modality) in the layout of today's tximport tables, features as rows and samples as columns, at 15 significant digits;
`gene_info` and `transcript_info`, the modality's `var` as written with the ID column first. All are `.tsv`.
In R, `read_h5mu_modality` and `read_h5mu_shared` of [read_h5mu.R](../../common/scripts/read_h5mu.R) read a modality and
the shared `obs`, every sheet value as text.
