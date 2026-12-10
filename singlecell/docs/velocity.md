# Velocity settings for single-cell workflows

WT velocity settings are resolved for each selected quantifier. Standard Split-Pipe
expression processing runs without velocity generation or attachment. Use Parse
STARsolo when Parse velocity matrices are required.

| Quantifier | Default when `quant.use_velo` is omitted | Explicit velocity request |
| --- | --- | --- |
| `splitpipe` | Disabled | Rejected before workflow execution |
| `parsebio_starsolo` / `parsebio_starsolo_rt` | Enabled | STARsolo matrix generation and attachment |
| `10x_starsolo` | Enabled | STARsolo matrix generation and attachment |

For other quantifiers, such as Cell Ranger, an omitted setting resolves to true, but
they produce no velocity layers. The parent-linked Parse TCR preset sets
`use_velo: false` explicitly, alongside its assay validation.

## Configuration

An ordinary Split-Pipe WT configuration needs no velocity override:

```yaml
quant:
  method: splitpipe
```

The workflow applies method defaults after loading the project, library-prep and
shared configuration. The shared defaults do not set `use_velo`. An omitted setting resolves to false for Split-Pipe and preserves
STARsolo's true default, including when the quantifier is changed from Split-Pipe
to Parse STARsolo in a project configuration.

Boolean settings are accepted. `use_velo: false` disables velocity for
all selected methods. `use_velo: true` requests it for all selected methods and is
therefore rejected if Split-Pipe is selected. The error identifies the unsupported
route and directs the operator to Parse STARsolo.

WT configurations can also supply a mapping for independent method selection:

```yaml
quant:
  method: splitpipe,parsebio_starsolo
  use_velo:
    splitpipe: false
    parsebio_starsolo: true
```

This keeps Split-Pipe expression processing free of velocity work while retaining
Parse STARsolo velocity generation, dependencies and AnnData layers. Omitting the
mapping produces the same defaults. A mapping entry takes a YAML boolean; omitted
entries use the method default. Unknown or unselected method names and nonboolean
values fail during workflow loading.

The automatically available `parsebio_starsolo_rt` representation shares the
`parsebio_starsolo` velocity choice. Setting either representation also sets the
other when both are available; explicit conflicting values are rejected. This
keeps their shared STARsolo execution configuration consistent.

BFQ delivery-method selection does not depend on these settings. Selecting multiple
quantifiers does not promise that every quantifier's results are included in a
standard BFQ bundle; request the intended analysis targets as usual.

## Existing configurations and retained workdirs

Default WT configurations produced by configmaker omit `use_velo` and get the method defaults.
An explicit project setting is kept in the generated configuration and validated by the workflow.

An old saved or manually expanded configuration may contain `use_velo: true`.
There is no reliable provenance distinguishing a copied historical default from a
deliberate request. If it selects Split-Pipe, review the intent and either remove
the setting to use method defaults, set it to false, or use the mapping above.
The workflow reports the unsupported request instead of silently discarding it.

Retained BFQ analysis workdirs contain their own workflow and configuration copies.
Updating the installed workflow alone does not change those copies. Apply reviewed
configuration/source changes through the normal operator recovery procedure.

## Support boundary and verification

The custom `splitpipe_velo.py` helper derives spliced/unspliced matrices from
transcript-assignment tables. It remains available, but is not a supported BFQ
biological-sample velocity delivery route. The matrix converter rejects explicit
Split-Pipe velocity attachment before reading expression matrices. Full Split-Pipe
velocity generation/aggregation and BAM-based reconstruction are not implemented.

`singlecell/.tests/test_splitpipe_velo.py` runs `splitpipe_velo.py` on a synthetic
transcript-assignment table and checks both matrices, with polars deprecation
warnings as errors so that APIs a later polars release removes are caught early.

`singlecell/.tests/test_velocity.py` exercises actual workflow configuration merging,
WT presets, STARsolo outputs/arguments, mixed-method aggregation, unsupported
requests and direct converter validation using synthetic inputs and dry runs.
Run it with the dependencies in `singlecell/.tests/requirements.txt`; it executes
no quantifiers, containers, downloads or SMTP delivery.

A server run of a normal Parse Split-Pipe WT project without a velocity override would
check expression matrices, sample/library metadata, doublet detection, QC, preprocessing,
reports and standard delivery. Where STARsolo velocity is enabled, it would check the
declared matrices and attached layers using the scientific validation procedure.
Local dry runs establish configuration and DAG behavior, not scientific output validity.
