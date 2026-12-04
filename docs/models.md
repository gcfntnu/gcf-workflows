# Statistical models

One set of flat keys for statistical models, shared by the workflows, so that a key means the same thing in smallrna,
rnaseq and later workflows (#548).

Models are Level 3.
The analyses they drive are separate targets (such as `analysis_all`), run on request downstream of `multiqc_report`.
The standard pipeline never reads models: a missing models file or a wrong model cannot stop it.

## Where models come from

```yaml
# config.yaml
models_file: models.yaml

# models.yaml: model names to models
treated_vs_control:
  ref_level: control
paired:
  ref_level: control
  block: subject
  contrasts: ["treated - control"]
```

- **Models** come from `models:` in the project configuration and from the file `models_file:` names.
  - The file has the same form as `models:`: model names to models.
  - The workflow does not look for a models file it is not given.
  - A model name defined in both is an error that names the model and both sources.
  - A model's name is its output folder: letters, digits, `_`, `.` and `-`.
- **Defaults** come from `model_defaults:` in `<workflow>/<workflow>.config`, a flat mapping of keys to values.
  - A project can override single defaults in its configuration, for example `model_defaults: {alpha: 0.01}`.
  - A model states only what differs, and a `null` in a model removes a default.
- **Simple models can be written before the run starts.**
  Their analysis still runs as its own Snakemake call after the standard targets, not in the same call: an error in
  a model found while Snakemake plans a call stops that whole call.
- **rnaseq** still uses its hand-written `load_model('models.yaml')` call and SARTools' own keys, until it moves onto
  these keys (#548).
  microbiome's `models:` is a different, older format, and is not covered here.

## Keys

A workflow's engine documents which keys it supports, and stops on any other.

| Key | Meaning |
| --- | --- |
| `condition` | the sample-sheet column of the variable of interest |
| `ref_level` | the condition's reference level; required |
| `contrasts` | expressions over the condition's levels, such as `treated - control` or `(low + high)/2 - control`; none: every level against `ref_level` |
| `covariates` | sample-sheet columns added as fixed nuisance terms |
| `block` | the sample-sheet column of correlated units: pairs, repeated measures |
| `formula` | a design formula such as `~ batch + treatment`, in place of `covariates` |
| `subset` | an expression on the sample sheet's columns, such as `tissue == 'liver'` |
| `exclude` | sample IDs left out |
| `feature` | what is counted, in the workflow's own words, when it counts more than one thing |
| `method` | `limma-voom`, `edger-qlf`, `edger-exact`, `deseq2` |
| `normalization` | `tmm`, `tmmwsp`, `rle`, `upperquartile`, `libsize`, `none` |
| `filter` | `filterByExpr`, `counts` (with `min_count` and `min_samples`), `none` |
| `alpha` | the significance level for adjusted p-values |
| `adjust` | the p-value adjustment: `BH`, `BY`, `holm`, `bonferroni`, `none` |
| `lfc` | the smallest log2 fold change tested for (TREAT) |

- **Role words, not tool words.**
  A key says what a variable is for, and the method decides how to use it.
- **`block`** covers pairs and repeated measures; there is no separate `pairing` key.
  - edgeR and DESeq2 add it as a fixed term.
  - limma adds it as a fixed term when the condition varies within the blocks (pairs), and estimates the correlation
    within blocks (`duplicateCorrelation`, `voomLmFit(block=)`) when it varies between them (repeated samples of a
    subject).
    A design that mixes the two is not decided yet (#564); until it is, the engine stops with a message.
- **Formulas** use the part of R's formula syntax that other formula parsers read the same way: terms, `+`, `:`, `*`,
  and `0 +` or `- 1`.
  There is no random-effect syntax such as `(1 | subject)`: that is what `block` is for.
- **Contrasts** are read as limma's `makeContrasts` reads them.
- **Library size** belongs to what a workflow counts, not to a key.
  In smallrna it is the sum of a sample's miRNA counts (#564).

## From a model to its engine

A rule passes a model to its engine as arguments, with the helpers in [common/models.smk](../common/models.smk):

```python
rule smallrna_de:
    ...
    params:
        script=src_gcf('rules/analysis/scripts/de.R'),
        args=lambda wildcards: model_args(wildcards.model)
    shell:
        'Rscript {params.script} --counts {input.counts} --output {output} {params.args:q}'
```

- **Merge.** `model_args()` merges the model over `model_defaults`.
- **Encoding.** Each key becomes `--<key>=<value>`, in key order:
  - a list becomes one comma-separated value, and a comma inside an item is an error;
  - `true` and `false` stay `true` and `false`;
  - a `null` or an empty list leaves the argument out;
  - a nested mapping is an error, because keys are flat.
- **Quoting.** `{params.args:q}` quotes every argument for the shell, including formulas, contrasts and expressions.
- **The logged command is what ran.**
  A changed model or a changed default reruns that model's job; reordering a file does not.
- **Quote levels that YAML would read as something else,** such as `ref_level: "no"` (YAML reads `no` as false) or
  `ref_level: "010"` (YAML reads `010` as 8).
- **When errors appear.** `get_models()` and `model_args()` stop with a message when Snakemake plans an analysis
  target, as does any key that selects a rule's inputs, such as `feature`.
  Everything else is the engine's to check, when its job runs.

## The engine

An engine is a script (R or Python) that a rule runs and that also runs without Snakemake, given the same arguments.
It must:

- take every value as an argument, with no defaults of its own, so the logged command is complete;
- reject any flag that is not exactly one of its own: R's optparse otherwise accepts a prefix (`--level` for
  `--ref_level`);
- compare levels as text;
- check values, sample-sheet columns, levels, `subset`, the formula and the contrasts, and stop with a message;
- write a record of what ran, with its package versions, beside its results.

## Defaults per workflow

| Workflow | `model_defaults` |
| --- | --- |
| smallrna | `condition: Sample_Group`, `method: limma-voom`, `normalization: tmmwsp`, `filter: filterByExpr`, `alpha: 0.05`, `adjust: BH` |
