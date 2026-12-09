"""Reference archive packaging checks use tiny text files, with no workflow or network."""
import gzip
import importlib.util
import os
from pathlib import Path
import subprocess
import sys

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / 'gcfdb/scripts/copy_10x_gtf.py'
spec = importlib.util.spec_from_file_location('copy_10x_gtf', SCRIPT)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


@pytest.mark.parametrize('compressed', [False, True])
def test_reference_annotation_cli_preserves_plain_and_compressed_bytes(tmp_path, compressed):
    genes = tmp_path / 'genes'
    genes.mkdir()
    expected = (b'# mixed reference annotation\n'
                b'GRCh38_chr1\tsynthetic\tgene\t1\t9\t.\t+\t.\tgene_id "GRCh38_example";\n'
                b'GRCm39_chr1\tsynthetic\tgene\t1\t9\t.\t+\t.\tgene_id "GRCm39_example";\n')
    source = genes / ('genes.gtf.gz' if compressed else 'genes.gtf')
    source.write_bytes(gzip.compress(expected) if compressed else expected)
    destination = tmp_path / 'anno/genes.gtf'
    subprocess.run([sys.executable, str(SCRIPT), str(genes), str(destination)], check=True)
    assert destination.read_bytes() == expected
    assert destination.stat().st_mode & 0o777 == 0o644


@pytest.mark.parametrize('ambiguous', [False, True])
def test_missing_or_ambiguous_annotation_preserves_existing_destination(tmp_path, ambiguous):
    genes = tmp_path / 'genes'
    genes.mkdir()
    if ambiguous:
        (genes / 'genes.gtf').write_text('plain')
        (genes / 'genes.gtf.gz').write_bytes(gzip.compress(b'compressed'))
    destination = tmp_path / 'retained.gtf'
    destination.write_bytes(b'previous annotation')
    with pytest.raises(ValueError, match='Expected exactly one'):
        module.copy_gtf(genes, destination)
    assert destination.read_bytes() == b'previous annotation'


def test_corrupt_gzip_preserves_existing_annotation(tmp_path):
    genes = tmp_path / 'genes'
    genes.mkdir()
    (genes / 'genes.gtf.gz').write_bytes(gzip.compress(b'new annotation')[:-4])
    destination = tmp_path / 'retained.gtf'
    destination.write_bytes(b'previous annotation')
    with pytest.raises(EOFError):
        module.copy_gtf(genes, destination)
    assert destination.read_bytes() == b'previous annotation'
    assert {path.name for path in tmp_path.iterdir()} == {'genes', 'retained.gtf'}


@pytest.mark.parametrize('has_buildref', [True, False])
@pytest.mark.parametrize('subcommand,legacy,arguments', [
    ('gex', 'mkref', ['--fasta', 'panel one/ref.fa', '--genes', 'panel one/anno.gtf', '--genome', 'test']),
    ('gtf', 'mkgtf', ['input.gtf', 'filtered.gtf', '--attribute=gene_biotype:protein_coding']),
])
def test_reference_command_for_the_selected_image(tmp_path, has_buildref, subcommand, legacy, arguments):
    executable = tmp_path / 'cellranger'
    executable.write_text(
        '#!/bin/sh\n'
        'if [ "$1 $2" = "buildref --help" ]; then exit "$PROBE_STATUS"; fi\n'
        'printf "%s\\n" "$@" > invocation\nexit 42\n'
    )
    executable.chmod(0o755)
    env = dict(os.environ, PATH=f'{tmp_path}:{os.environ["PATH"]}', PROBE_STATUS='0' if has_buildref else '2')
    script = Path(__file__).resolve().parents[1] / 'rules/quant/scripts/cellranger_buildref.sh'
    result = subprocess.run(['bash', str(script), subcommand, *arguments], cwd=tmp_path, env=env)
    assert result.returncode == 42
    expected = ['buildref', subcommand] if has_buildref else [legacy]
    assert (tmp_path / 'invocation').read_text().splitlines() == expected + arguments
