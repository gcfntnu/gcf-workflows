# WGS tests

`test_bfq_qc.py` holds the synthetic regression tests of the QC delivery described in the [WGS README](../README.md#outputs-in-bfq).
They are not run by CI; the command and environment are in the [development guide](../../docs/development.md#run-the-checks).

These tests execute the actual QC delivery rule with tiny fixture files. They
cover differing sample timestamps, preserved source contents and timestamps,
all four delivered outputs, a no-op second run, replacement of legacy symlinks,
incomplete Qualimap reports,
empty metrics and missing inputs. They do not execute scientific tools or use
containers. The `Snakefile`, `config.yaml` and `data` fixtures are for
the full workflow dry-run used by the repository's `test-all.sh`.
