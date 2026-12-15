"""The seven raw-read entries load this before defaults or sample selection."""
import os
import sys

# The installed snakemake command shares bin/ with a script named configmaker.py.
_import_path = sys.path[:]
try:
    _bin = os.path.dirname(os.path.realpath(sys.argv[0]))
    sys.path[:] = [p for p in sys.path if not p or os.path.realpath(p) != _bin]
    from configmaker.project_format import read_project, write_samples
finally:
    sys.path[:] = _import_path

SAMPLE_ROWS = read_project(config)
SAMPLES = list(SAMPLE_ROWS)
