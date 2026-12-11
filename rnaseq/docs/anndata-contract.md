# Bulk RNA-seq MuData contract (v0)

## Scope

Version 0 is a draft, before the contract's first release: fields can still change without a new version, and an
object written under an earlier draft is rebuilt from the retained inputs, not migrated (#605).

This contract defines the canonical object of a bulk RNA-seq quantification in `gcf-workflows`: a MuData file (`.h5mu`)
with a gene and a transcript modality over one sample table. Salmon is the one quantification it covers today.
It follows the [small-RNA contract](../../smallrna/docs/anndata-contract.md) where the two kinds of object meet (the
sample table, `uns['reference']`, the build → validate pattern), and it is specific to the rnaseq workflow until a
repository-level contract exists (#548).

**Status.** The writer builds and validates the object (`rnaseq_mudata.py build`, `validate`, rule `salmon_mudata`), but
no default target requests it yet: the delivered tables still come from the tximport rules. Exports of the delivered
tables from the object, a tested R reader and the function for scaled counts come next, then the production switch.

The object holds what downstream analysis needs: counts, abundances and effective lengths, the sample design, and the
features' annotation. Provenance (images beyond the importer's, commits, Salmon's run information, reference files and
checksums) and QC are recorded outside it.

## The object

`quant/salmon/salmon.h5mu`, with the modalities `gene` and `transcript`, in that order.

| Part | Content |
| --- | --- |
| `obs` (shared, and the same in both modalities) | one row per `Sample_ID`: the sample sheet's design columns |
| `mod['gene']` | `X`: estimated counts per gene; `layers['abundance']`: TPM; `layers['length']`: effective length; `var`: gcfdb's gene table; all dense |
| `mod['transcript']` | `X`: estimated counts per transcript, sparse; `layers['abundance']`: TPM, sparse; `layers['length']`: effective length, dense; `var`: gcfdb's transcript table |
| `uns` | contract version, route, importer, the counts mode, what `X` and the layers hold, the reference |

## 1. Observations

- **One row per `Sample_ID` as written: the submitted item, quantified once.** Every lane, run and FASTQ file of a
  `Sample_ID` is merged before Salmon runs, so lane and run identity is not in the object. A row is neither claimed to be
  one library nor to be a biological sample distinct from the other rows: two submitted items from one source are two
  rows, never merged. `obs_names` are the workflow's sample IDs.
- **No sample sheet column name is reserved beyond `Sample_ID`.** Which column identifies an individual or the same
  material in another assay is to be a project-level declaration recorded in the object (#604), built when an analysis
  needs it. Until then the replicate structure of an analysis is named by its model (#548), from ordinary project columns.
- **The sample sheet is carried as written**, in the shared `obs` and in each modality's `obs` alike, by the reading the
  small-RNA object uses ([common/scripts/sample_sheet.py](../../common/scripts/sample_sheet.py)): every value is the
  text of `sample_info.tsv` (`010` stays `010`, `2.10` stays `2.10`, `NA` stays `NA`), a gap is an empty string, and no
  type is inferred; an analysis that needs a number converts the text. The file columns (`R1`, `R2`, `paired_end`) are
  left out. A `/` in a column name is written as `%2F` (`%` as `%25`), and a column named `_index`, a name anndata
  reserves, as `%5Findex` (small RNA's object does not escape it); `uns['obs_column_names']` maps the written names back:
  a reader renames through it. Every quantified sample must have a row; rows of other samples are left out.
- **Order: the order of the project configuration's `samples:`** (the workflow's `SAMPLES`). Rule
  `salmon_object_inputs` gives tximport the `quant.sf` files in that order, so the tables' columns follow it, and the
  writer stops unless they are exactly its `--samples`. It is also the column order of `salmon_tximport`'s RDS and of
  today's delivered tables. It is neither sorted nor the sample sheet's row order.
- **No library totals are stored.** A sample's total is the row sum of `mod['gene'].X` (equal to that of
  `mod['transcript'].X`, the same reads).

## 2. Values

Both modalities hold tximport's import of Salmon's `quant.sf` (`txOut`, then `summarizeToGene`), with
`countsFromAbundance = "no"`: the original counts. `uns['counts_from_abundance']` records `'no'`, in the file and in each
modality's `uns`.

- **`X`: estimated counts**, Salmon's `NumReads`: fractional, float64, never rounded or cast.
- **`layers['abundance']`: TPM**, as Salmon printed it (six decimals).
- **`layers['length']`: effective length in bases**, per sample and feature. It is the input to an offset; offsets
  themselves belong to the analysis.
- **Transcripts:** the three columns of `quant.sf` as read. At zero abundance a transcript's length is still Salmon's
  computed effective length.
- **Genes:** `X` and `abundance` are the sums of the gene's transcripts; `length` is the abundance-weighted mean of their
  effective lengths. **Where the gene's abundance is 0, `layers['length']` holds tximport's imputation over the
  object's libraries, not a measurement:** the geometric mean of the gene's lengths in the libraries where its abundance
  is not 0, or, when it is 0 in every library, the mean over its transcripts of their mean effective length. A gene can
  have reads and an abundance of 0 when its transcripts' TPMs print as 0. The imputed value depends on which libraries
  are in the object, so an analysis of a subset re-imputes over its own libraries (the scaled-count function will).
- **Undivided counts.** The object alone gives the counts without the overdispersion that edgeR derives from Salmon's
  Gibbs draws (`DGEListFromTximport`'s default with draws divides by it). An analysis that wants it computes it from the
  draws (section 6) for its own samples.

## 3. Features

- **Transcripts: every target Salmon quantified, zero-count ones included, in Salmon's target order** (the index's;
  the order of `quant.sf`, the RDS and today's tables). Transcripts the index collapsed as duplicates
  (`keep_duplicates: false`) are not quantified and not in the object; the index lists them in its
  `duplicate_clusters.tsv`.
- **Genes: those with a quantified transcript, in code-point order of `gene_id`.** This is tximport's order with byte
  collation; the supplier sets that collation, so the host's locale does not change it (it would for mixed-case IDs).
- `var_names` are the reference table's `transcript_id` and `gene_id` as written: unversioned for Ensembl genes, and
  transcript IDs as the index names them.
- **`var` is gcfdb's table as written**, `transcripts.tsv` and `genes.tsv` under `REF_DIR/anno/`, every column as text
  (`NA` stays `NA`, a gap is an empty string), the ID column as the index. The validator requires only
  `mod['transcript'].var['gene_id']`. An Ensembl reference also gives `gene_version`, `gene_name` and `gene_biotype`
  (and the transcript table `transcript_version`, `transcript_biotype`, `transcript_name`, ...); other references give
  what their GTF holds. An analysis that needs one of those columns checks for it itself and stops if it is absent.
  Identifier maps (e.g. to Entrez IDs) join later by `gene_id`, with the release in `uns['reference']`.

## 4. `uns`

| Key | Content |
| --- | --- |
| `contract` | `name` (`rnaseq MuData`), `version` (`0`), `document` (this file) |
| `route` | `salmon` |
| `importer` | `name` (`tximport`), `version` (the installed package's, recorded by the supplier), `image` (the `tximport` image of `docker.config`) |
| `counts_from_abundance` | `no`; also in each modality's `uns` |
| `values` | what `X`, `abundance` and `length` hold, in words |
| `reference` | `organism`, `genome_assembly` (e.g. `GRCh38`) and `gene_annotation` (e.g. `Ensembl 116`), the small-RNA object's field names. With a project `ref_dir`, whose release the workflow does not know, `gene_annotation` is `ref_dir` and `genome_assembly` empty; no path is recorded (the small-RNA object writes the GTF's path there) |
| `obs_column_names` | only when a sample sheet column name had a `/` or `%` or was `_index`: the written names mapped back |

## 5. Validation

`build` checks the object before it writes it and stops on any failed rule; `validate` checks a written file.

The validator's rules (`rnaseq_mudata.py check`):
- the modalities are `gene`, `transcript`, in that order;
- `obs_names` are unique and non-empty; each modality's `obs_names` and `obs` equal the shared ones; every `obs`
  column is text;
- in each modality: `var_names` unique and non-empty; every `var` value text, no missing value; exactly the layers `abundance` and
  `length`; `X` and both layers float64, finite, non-negative, lengths positive; the transcript modality's `X` and
  `abundance` sparse CSR, every other matrix dense; `uns['counts_from_abundance']` is `no`;
- the genes are in code-point order of `gene_id`;
- `mod['transcript'].var['gene_id']` names only genes of the gene modality, and every gene has a transcript;
- `uns` has the contract of this version, `counts_from_abundance` `no`, the three reference fields and the importer
  with its version and image;
- the gene modality's `X` and `abundance` are the sums of its transcripts', and its `length` follows section 2's rule,
  each to 1e-12 relative (the sums are taken in another order than R's).

The build also stops, before the object exists, when:
- one library's targets differ from another's in name or order (tximport's check, in the supplier);
- a quantified target has no gene in the transcript table (`summarizeToGene` would drop it silently), or the table
  lists a transcript twice or without a `gene_id`;
- the quantification folders are not the workflow's samples in its order (the supplier gets them as a param, so a new
  order reruns it), or the supplier's tables disagree in features or libraries, or their libraries are not those
  samples;
- the importer is not tximport or its counts mode is not `no`;
- a sample has no sample sheet row, or the sheet lists a sample twice;
- a feature has no row in its gcfdb table.

## 6. What is not in the object, and where it is

- **Salmon's Gibbs draws** stay in the tximport RDS of rule `salmon_tximport`
  (`quant/salmon/tximport/transcriptome_salmon.rds`, delivered as `bfq/exprs/tx_salmon.rds`). Its `infReps` are aligned
  with the transcript modality by position: both follow Salmon's target order. Inferential variances, overdispersion
  and swish-type analyses read them there.
- **Scaled counts** (`lengthScaledTPM`, `scaledTPM`, `dtuScaledTPM`) are coming as a function in R and Python
  (tximport's formula over the analysis's own samples, with gene lengths re-imputed over them), not as layers.
- **Transformed values** (VST, rlog) are derived products of the counts, not part of the object.
- **No protocol record:** no 3′-tagged kit is configured; a counting route without lengths would need a contract revision.
- Model offsets, normalization factors and quality summaries belong to the analysis or to QC.

## 7. Inputs and reruns

- Rule `salmon_object_inputs` (the `tximport` image, one thread) runs
  [rnaseq_object_inputs.R](../rules/quant/scripts/rnaseq_object_inputs.R): tximport on every `quant.sf` without the
  draws, written as six private tables, `quant/salmon/object/{tx,gene}_{counts,abundance,length}.tsv.gz`, at 17
  significant digits, so they read back to the same doubles, and `importer.tsv`, the tximport version and counts mode.
  A table's header is its first row, read as written, so a library may have any name, `gene_id` included. Its
  `samples` param, the workflow's `SAMPLES` in order, reruns it when the order changes: Snakemake's input trigger
  ignores the order of the files.
- Rule `salmon_mudata` (the `scanpy` image) runs [rnaseq_mudata.py](../rules/quant/scripts/rnaseq_mudata.py) `build` on
  them with the sample sheet and the gcfdb tables. Its `contract_revision` param is its rerun trigger: changing it
  rebuilds an object written under an earlier draft, from the retained tables.
