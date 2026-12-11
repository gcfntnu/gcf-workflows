"""The tximport rules' commands, as the rules write them, on the synthetic Salmon fixture (fixture/README.md): the
transcript TPM table holds Salmon's TPM, not the estimated counts (#739).

Runs with TXIMPORT_RSCRIPT, an Rscript in the `tximport` image of docker.config (CI: .github/scripts/Rscript-tximport);
skipped without it."""
import os
from pathlib import Path
import re
import shlex
import subprocess
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

RSCRIPT = os.environ.get('TXIMPORT_RSCRIPT')
if not RSCRIPT:
    pytest.skip('TXIMPORT_RSCRIPT: an Rscript in the tximport image of docker.config', allow_module_level=True)

ROOT = Path(__file__).resolve().parents[2]
RULES = ROOT / 'rnaseq/rules/quant'
FIXTURE = Path(__file__).resolve().parent / 'fixture'
LIBRARIES = ['L1', 'L2', 'L3', 'L4']


def shell_template(smk, rule):
    """The rule's shell command as written: its adjacent quoted fragments joined, commented-out fragments left out."""
    text = smk.read_text()
    block = re.search(rf'^rule {rule}:\n(.*?)(?=^rule |\Z)', text, re.S | re.M).group(1)
    shell = block[block.index('    shell:\n') + len('    shell:\n'):]
    fragments = []
    for line in shell.splitlines():
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        fragments.append(re.fullmatch(r"'([^']*)'", line).group(1))
    return ''.join(fragments)


def run_rule(smk, rule, **values):
    """Runs the rule's command with Rscript replaced by TXIMPORT_RSCRIPT; values fill {input}, {output}, {params}."""
    fields = {k: SimpleNamespace(**v) if isinstance(v, dict) else v for k, v in values.items()}
    argv = shlex.split(shell_template(smk, rule).format(**fields))
    assert argv[0] == 'Rscript', argv
    result = subprocess.run([RSCRIPT, *argv[1:]], capture_output=True, text=True, timeout=600)
    assert result.returncode == 0, result.stderr


def read_table(path):
    return pd.read_csv(path, sep='\t', index_col=0, float_precision='round_trip')


@pytest.fixture(scope='module')
def rds(tmp_path_factory):
    out = tmp_path_factory.mktemp('tximport') / 'transcriptome_salmon.rds'
    files = ' '.join(str(FIXTURE / 'salmon' / lib / 'quant.sf') for lib in LIBRARIES)
    run_rule(RULES / 'salmon.smk', 'salmon_tximport', input={'files': files, 'txinfo': FIXTURE / 'transcripts.tsv'},
             params={'script': RULES / 'scripts/tximport.R'}, output=out)
    return out


def quant_sf(column):
    """One column of every library's quant.sf, targets × libraries."""
    return pd.DataFrame({lib: pd.read_csv(FIXTURE / 'salmon' / lib / 'quant.sf', sep='\t', index_col=0)[column] for lib in LIBRARIES})


def test_transcript_tpm_is_salmon_tpm_not_counts(rds, tmp_path):
    out = tmp_path / 'transcript_tpm.tsv'
    run_rule(RULES / 'tximport.smk', 'tximport_transcript_tpm', input={'rds': rds},
             params={'script': RULES / 'scripts/tximport2csv.R'}, output=out)
    table = read_table(out)
    tpm, counts = quant_sf('TPM'), quant_sf('NumReads')
    assert list(table.columns) == LIBRARIES
    assert sorted(table.index) == sorted(tpm.index)
    table = table.loc[tpm.index]
    # quant.sf writes TPM to 6 significant digits; tximport keeps them as read, and write.table writes up to 15
    np.testing.assert_allclose(table.to_numpy(), tpm.to_numpy(), rtol=1e-12, atol=0)
    assert not np.allclose(table.to_numpy(), counts.to_numpy())
