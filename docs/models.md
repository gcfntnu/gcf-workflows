# Statistical models

One set of flat keys for statistical models, shared by the workflows, so that a key means the same thing in smallrna,
rnaseq and later workflows (#548).

This is a convenience for recurring analyses, not a framework for research code. It describes the current
implementation: small-RNA differential expression and rnaseq's gene- and transcript-level [differential expression](../rnaseq/docs/differential-expression.md) and [differential transcript usage](../rnaseq/docs/differential-usage.md) (rnaseq's SARTools rules are deprecated and no longer run, below); its direction, including literal formulas with the engine's native semantics, is in the
[downstream analysis architecture](analysis-architecture.md#model-specification-for-recurring-analyses).

Models drive independent analyses: work on the files the workflow's rules write in the project folder (the route's object
under `quant/`), not on the delivery, run on request after production
([terms](analysis-architecture.md#service-levels-and-terms)).
Production (`multiqc_report`) and analyses carry different maintenance and test obligations: see the three tiers in the
[requirements](analysis-architecture.md#requirements) of the analysis architecture.
The two never share a run: production never includes an analysis entry file or `common/models.smk`, so a wrong model,
a missing models file or a broken analysis run this way cannot stop it.

Two workflows include analysis rules in production ([include order](architecture.md#include-order)):

- microbiome includes its analysis rules, which read `models:` (in an older format of their own) when the Snakefile is
  read;
- singlecell includes its analysis rules (automatic QC).

## Running an analysis

Each analysis is its own entry file, `<workflow>/analysis/<name>.smk`, run with the project's configuration from the
project directory after production, or from a workspace of its own:

```bash
snakemake -s src/gcf-workflows/smallrna/analysis/de.smk --configfile config.yaml --cores 8 de_all
```

```python
# smallrna/analysis/de.smk
include: '../../common/models.smk'                 # nothing of production

DE_DEFAULTS = join(str(workflow.current_basedir), 'de.defaults.yaml')   # this analysis's defaults, next to it
DE_OBJECT = de_setting('de_object', <the route's object under quant/>)   # each input a key

rule smallrna_de:
    input:
        object=DE_OBJECT,
    output:
        results=join(DE_DIR, '{model}', 'results.tsv'),
    ...
    params:
        script=join(str(workflow.current_basedir), 'scripts', 'de.R'),
        args=lambda wildcards: model_args(wildcards.model, DE_DEFAULTS, reserved=DE_IO)   # DE_IO: the rule's own flags
    shell:
        'Rscript {params.script:q} --name={wildcards.model:q} --object={input.object:q} --results={output.results:q} ... {params.args:q}'

rule de_all:
    input: de_models   # every model of get_models()
```

- **Nothing of production is included.** The analysis reads existing files: its inputs and output folder are
  keys, whose defaults are the project's files. A missing input stops the call; it never plans the production job that
  would make it, and it never rebuilds a production output.
  So run it after a complete production run; it reads rule outputs in the project folder, not a delivery.
- **The file run is the analysis.** No key lists analyses, and a broken analysis affects neither production nor another
  analysis.
  Code shared by analyses goes in a file that the analyses needing it include.
- **Each entry file comes with dry-run tests**; the first is smallrna's
  [differential expression](../smallrna/docs/differential-expression.md).

## Where models come from

```yaml
# config.yaml
models_file: models.yaml

# models.yaml: model names to models
treated_vs_control:
  ref_level: control
paired:
  ref_level: control
  pairs: subject
  contrasts: ["treated - control"]
```

- **Models** come from `models:` in the project configuration and from the file `models_file:` names.
  - The file has the same form as `models:`: model names to models.
  - The workflow does not look for a models file it is not given.
  - A model name defined in both, or twice in the file, is an error.
  - A model's name is its output folder: it starts with a letter or digit, and holds only letters, digits, `_`, `.` and
    `-`. Quote a name that YAML would read as a number or a boolean, such as `"1"` or `"no"`.
- **Defaults** are the analysis's own: a flat file next to its entry file, such as `smallrna/analysis/de.defaults.yaml`.
  A model states only what differs, and a `null` in a model removes a default.
  There are no project-wide defaults: a project's models state what the project needs.
- **Simple models can be written before the run starts.**
  Their analysis still runs as its own call after production.
- **rnaseq**'s SARTools rules are deprecated and no longer run (their files are kept in the tree); rnaseq's models are
  read by the entry files `rnaseq/analysis/de.smk`, `explore.smk` and `dtu.smk`, with these keys.
  microbiome's `models:` is a different, older format, and is not covered here.

## Keys

A workflow's engine documents which keys it supports, and stops on any other.

| Key | Meaning |
| --- | --- |
| `condition` | the sample-sheet column of the variable of interest |
| `ref_level` | the condition's reference level; required |
| `contrasts` | expressions over the condition's levels, such as `treated - control` or `(low + high)/2 - control`; none: every level against `ref_level` |
| `covariates` | sample-sheet columns added as fixed nuisance terms |
| `continuous` | sample-sheet columns added as numeric slopes; a value that is not a number stops |
| `batch` | sample-sheet columns of technical groupings (run, plate), added as fixed terms and recorded as batch |
| `pairs` | the sample-sheet column of units sampled under several levels of the condition, added as a fixed term |
| `block` | the sample-sheet column of units with repeated samples, whose correlation within units is estimated |
| `formula` | a design formula such as `~ batch + treatment`, in place of `covariates`, `continuous`, `batch` and `pairs` |
| `subset` | an expression on the sample sheet's columns, such as `tissue == 'liver'` |
| `exclude` | sample IDs left out |
| `feature` | what is counted, in the workflow's own words, when it counts more than one thing; rnaseq: `gene` (default) or `transcript` |
| `type` | what a model tests, in the workflow's own words; smallrna: `mirna` (default), `isomir`, `usage` |
| `composition` | for a test of usage (how a feature's reads divide over its parts): which division; smallrna: `isomir` or `canonical`, required for `type: usage` and refused otherwise |
| `method` | `limma-voom`, `edger-qlf` or `deseq2`. smallrna accepts `limma-voom` only: its `mirna` and `isomir` models fit it, `usage` models pass the same check and fit log odds with `lmFit`. rnaseq fits all three, one rule each |
| `dtu_method` | differential transcript usage (rnaseq): `edger-diffsplice` (default), `limma-diffsplice`, `saturn` or `limma-logodds`; a key of its own, since a model shared with DE keeps DE's `method` |
| `normalization` | `tmm`, `tmmwsp`, `rle`, `upperquartile`, `libsize`, `none` |
| `filter` | `filterByExpr`, `counts` (with `min_count` and `min_samples`), `none` |
| `alpha` | the significance level for adjusted p-values |
| `adjust` | the p-value adjustment: `BH`, `BY`, `holm`, `hochberg`, `hommel`, `bonferroni`, `none` |
| `lfc` | the smallest log2 fold change tested for (TREAT) |
| `transform` | exploratory analysis: the transform the figures are drawn on; rnaseq: `logcpm` (default), `vst` or `rlog` |
| `top` | exploratory analysis: how many of the most variable features the figures use (default 500) |

rnaseq's exploratory analysis also explores one set named `all`, every sample by `Sample_Group`, so no model may be named `all`.

rnaseq's three entries share `models:`, and each leaves out the keys only the others read: `method`, `feature` and `lfc`
(DE), `transform` and `top` (exploration), `dtu_method` (differential transcript usage). Any other key reaches each
engine, which stops on one it does not support.

- **Role words, not tool words.**
  A key says what a variable is for, and the method decides how to use it.
- **`pairs` and `block`** are two keys, and nothing is detected from the data.
  `pairs` is a fixed term in every method, and stops when a used unit holds one level of the condition only.
  `block` is the correlation within units (`voomLmFit(block=)`), so limma-voom only; the other methods stop.
  The two in one model stop, and a column has one role.
- **Formulas** use the part of R's formula syntax that other formula parsers read the same way: terms, `+`, `:`, `*`,
  and `0 +` or `- 1`.
  There is no random-effect syntax such as `(1 | subject)`: that is what `block` is for.
- **Contrasts** are read as limma's `makeContrasts` reads them.
  A formula with an interaction involving the condition (such as `~ treatment * tissue`) makes a contrast between the
  condition's levels ambiguous: its effect can differ between tissues.
  Until a later version defines that, the engine stops on such a formula.
- **Library size** belongs to what a workflow counts, not to a key.
  In smallrna it is a sample's total in the counted miRNA matrix, before filtering
  ([differential expression](../smallrna/docs/differential-expression.md#what-it-tests)), for every `type`.
- **`feature`, `type` and `composition`** choose a model's rule and its inputs, so they are checked when the call is
  planned (below); in rnaseq a `transcript` model of `limma-voom` or `edger-qlf` also reads Salmon's folders
  ([transcript level](../rnaseq/docs/differential-expression.md#transcript-level)); in smallrna a `usage` model's results go to a folder of their own
  ([isomir and usage models](../smallrna/docs/differential-expression.md#isomir-and-usage-models)).

## From a model to its engine

[common/models.smk](../common/models.smk) holds the helpers, functions only:

- **`get_models()`** returns the models of `models:` and of the models file.
- **`model_args(name, defaults, reserved, skip)`** merges the model over the analysis's defaults file and returns its
  arguments, for `{params.args:q}`.
  - Each key becomes `--<key>=<value>`, in key order.
  - A list becomes one comma-separated value, and a comma inside an item is an error.
  - `true` and `false` stay `true` and `false`.
  - A `null` or an empty list leaves the argument out.
  - A nested mapping, a line break or another control character in a value is an error.
  - `reserved` lists the rule's own flags, such as `object` and `results`. A model that sets one is an error, so it
    cannot replace a rule's input or output.
  - `skip` lists keys of another analysis sharing `models:`, left out; any other key reaches the engine, which stops on it.
- **`analysis_first()`, `analysis_io()` and `analysis_quant()`** give rnaseq's entry files a setting in production's order, their `<name>_object` and `<name>_dir`, and `<name>_quant`, the folder of the per-sample quantification folders.
- **Quoting.** `{params.args:q}` quotes every argument for the shell, including formulas, contrasts and expressions.
- **The logged command is what ran.**
  A changed model or a changed default reruns that model's job; reordering a file does not.
  For this the params function takes only `wildcards`: Snakemake does not compare a params function that also takes
  `input`.
- **Quote levels that YAML would read as something else,** such as `ref_level: "no"` (YAML reads `no` as false) or
  `ref_level: "010"` (YAML reads `010` as 8).
- **When errors appear.** `get_models()` and `model_args()` stop with a message when Snakemake plans an analysis
  call, as does any key that selects a rule's inputs, such as `feature`, `type` or `composition`.
  Everything else is the engine's to check, when its job runs.

## The engine

An engine is a script (R or Python) that a rule runs and that also runs without Snakemake, given the same arguments.
It must:

- take every value as an argument, with no defaults of its own, so the logged command is complete;
- reject any flag that is not exactly one of its own: R's optparse otherwise accepts a prefix (`--level` for
  `--ref_level`);
- compare levels as text, and match sample IDs exactly as written, spaces included;
- check values, sample-sheet columns, levels, `subset`, the formula and the contrasts, and stop with a message;
- reject numbers that are not finite, such as `.inf`;
- check that the reference level and every level a contrast names still have samples after `subset`, `exclude` and
  the count input have removed some;
- write a record of what ran, with its package versions, beside its results.
