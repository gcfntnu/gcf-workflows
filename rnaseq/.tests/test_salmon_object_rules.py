"""The bulk object's rules (#605) in the rnaseq test project, by dry run: the object's sample order is the order of the
configuration's `samples:` (SAMPLES, then the supplier's files, then the writer's --samples), and no default target
requests the object yet. Needs snakemake (the CI environment)."""
import os
from pathlib import Path
import re
import subprocess
import sys

import pytest
import yaml

TESTS = Path(__file__).resolve().parent
TARGET = 'data/tmp/rnaseq/quant/salmon/salmon.h5mu'
ENV = {k: v for k, v in os.environ.items() if k not in ('GCF_EXT', 'GCF_INTERIM', 'GCF_FASTQ', 'GCF_SECRET', 'GCF_REFDIR')}


def snakemake(workdir, *args):
    result = subprocess.run([sys.executable, '-m', 'snakemake', '-n', '-p', '--cores', '1', *args], cwd=workdir, env=ENV,
                            capture_output=True, text=True, timeout=600)
    assert result.returncode == 0, result.stdout + result.stderr
    return result.stdout + result.stderr


def project(tmp_path, order):
    """The rnaseq test project with its samples listed in `order`."""
    config = yaml.safe_load((TESTS / 'config.yaml').read_text())
    assert sorted(config['samples']) == sorted(order)
    config['samples'] = {name: config['samples'][name] for name in order}
    (tmp_path / 'config.yaml').write_text(yaml.safe_dump(config, sort_keys=False))
    (tmp_path / 'Snakefile').write_text(f"pepfile:\n    {str(TESTS / 'pep/pep_config.yaml')!r}\nconfigfile:\n    'config.yaml'\n\n"
                                        f"include:\n    {str(TESTS.parent / 'rnaseq.smk')!r}\n")
    (tmp_path / 'data' / 'ext').mkdir(parents=True)  # the project's own (an empty folder is not in the checkout)
    (tmp_path / 'data' / 'raw').symlink_to(TESTS / 'data' / 'raw')
    return tmp_path


def command(output, rule):
    block = output[output.index('rule {}:'.format(rule)):]
    return re.search(r'^Shell command: (.*)$', block, re.M).group(1)


def test_the_sample_order_is_the_configurations(tmp_path):
    order = ['GRPC_2', 'GRPA_1', 'GRPD_2', 'GRPB_2']
    output = snakemake(project(tmp_path, order), TARGET)
    supplier = command(output, 'salmon_object_inputs').split()
    files = [w for w in supplier if w.endswith('/quant.sf')]
    assert [Path(f).parent.name for f in files] == order
    i = supplier.index('--samples')  # a param, so a new order reruns the supplier too
    assert supplier[i + 1:i + 1 + len(order)] == order
    writer = command(output, 'salmon_mudata').split()
    i = writer.index('--samples')
    assert writer[i + 1:i + 1 + len(order)] == order and writer[i + 1 + len(order)].startswith('--')
    assert "--organism homo_sapiens --genome-assembly=GRCh38 --gene-annotation='Ensembl 116'" in command(output, 'salmon_mudata')


def test_a_project_ref_dir_gives_an_empty_assembly_the_writer_can_read(tmp_path):
    """Snakemake renders an empty :q value as nothing, so the value is attached to its option."""
    (tmp_path / 'project').mkdir()
    work = project(tmp_path / 'project', ['GRPA_1', 'GRPB_2', 'GRPC_2', 'GRPD_2'])
    ref = tmp_path / 'ref'
    for name in ('anno/genes.gtf', 'anno/transcripts.tsv', 'anno/genes.tsv', 'index/transcriptome/salmon/info.json'):
        (ref / name).parent.mkdir(parents=True, exist_ok=True)
        (ref / name).touch()
    output = snakemake(work, TARGET, '--config', f'ref_dir={ref}')
    assert ' --genome-assembly= --gene-annotation=ref_dir ' in command(output, 'salmon_mudata')


@pytest.mark.parametrize('target', [[], ['multiqc_report']], ids=['default', 'multiqc_report'])
def test_no_default_target_requests_the_object_yet(target):
    output = snakemake(TESTS, *target)
    assert 'salmon_object_inputs' not in output and 'salmon_mudata' not in output
