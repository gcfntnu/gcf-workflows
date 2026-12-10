"""Follow the selected reference through the expanded Cell Ranger and BFQ report commands."""
import os
import re
import shlex
import subprocess
import sys

import pytest
import yaml

from test_velocity import TENX_KIT, WORKFLOW, protected_env

DB = yaml.safe_load((WORKFLOW.parents[1] / 'main.config').read_text())['db']
COUNT_TARGET = '_tmp_libA/outs/web_summary.html'


def plan(work, organism, target='multiqc_report', expect_success=True, **settings):
    config = dict(workflow='singlecell', organism=organism, project_id=['SYNTHETIC'], libprepkit=TENX_KIT,
                  machine='Synthetic sequencer', read_geometry=[28, 90],
                  samples={'libA': {'R1': 'libA_R1.fastq.gz', 'R2': 'libA_R2.fastq.gz'}}, **settings)
    (work / 'config.yaml').write_text(yaml.safe_dump(config))
    (work / 'pep.yaml').write_text('pep_version: 2.0.0\nsample_table: samples.csv\n')
    (work / 'samples.csv').write_text('sample_name,R1,R2,paired_end\nlibA,libA_R1.fastq.gz,libA_R2.fastq.gz,1\n')
    (work / 'Snakefile').write_text(f'pepfile: "pep.yaml"\nconfigfile: "config.yaml"\ninclude: {str(WORKFLOW)!r}\n')
    fastqs = work / 'data/raw/fastq'
    fastqs.mkdir(parents=True)
    for name in config['samples']['libA'].values():
        (fastqs / name).touch()
    assert not (work / 'data/ext').exists()
    result = subprocess.run([sys.executable, '-m', 'snakemake', '-n', '-p', '--cores', '1', target],
                            cwd=work, env=protected_env(work), capture_output=True, text=True, timeout=120)
    log = result.stdout + result.stderr
    assert (result.returncode == 0) == expect_success, log
    if expect_success and target == 'multiqc_report':
        assert 'rule multiqc_report:' in log
    return log


def arguments(log, command, flag):
    values = set()
    for line in log.splitlines():
        if command in line and flag in line:
            args = shlex.split(line)
            values.add(args[args.index(flag) + 1])
    assert values, f'Missing {command} {flag} from dry run:\n{log}'
    return values


def assert_local_build(log, ref):
    genome, = arguments(log, 'cellranger_buildref.sh gex ', '--genome')
    assert re.fullmatch(r'[a-zA-Z0-9_-]+', genome), genome
    assert arguments(log, 'cellranger_buildref.sh gex ', '--fasta') == {f'{ref}/fasta/genome.fa'}
    assert arguments(log, 'cellranger_buildref.sh gex ', '--genes') == {f'{ref}/anno/genes.gtf'}
    assert arguments(log, 'cellranger count ', '--transcriptome') == {f'{ref}/cellranger'}
    mkref_job = log.split('rule cellranger_mkref:\n', 1)[1].split('Shell command:', 1)[0]
    outputs = next(line for line in mkref_job.splitlines() if line.startswith('    output: '))
    assert f'{ref}/cellranger/reference.json' in outputs.removeprefix('    output: ').split(', ')


def assert_gene_metadata(log, ref):
    assert arguments(log, 'bedtools getfasta ', '-fi') == {f'{ref}/fasta/genome.fa'}
    assert arguments(log, 'bedtools getfasta ', '-bed') == {f'{ref}/anno/exons.bed'}
    assert arguments(log, 'gtf2tsv.py ', '--fasta') == {f'{ref}/fasta/exons.fa'}
    assert arguments(log, 'gtf2tsv.py ', '--gtf') == {f'{ref}/anno/genes.gtf'}
    assert arguments(log, 'gtf2tsv.py ', '--output') == {f'{ref}/anno/genes.tsv'}
    assert arguments(log, 'convert_scanpy.py ', '--feature-info') == {f'{ref}/anno/genes.tsv'}


@pytest.mark.parametrize('organism,assembly,provider,settings', [
    ('salmo_salar', 'Ssal_v3.1', 'ensembl', {}),
    ('arabidopsis_thaliana', 'TAIR10', 'ensemblgenomes', {'db': {'10xgenomics': {'release': None}}}),
    ('rattus_norvegicus', 'GRCr8', 'ensembl', {'db': {'10xgenomics': {'release': '2024-A'}}}),
])
def test_ensembl_fallback_through_reporting(tmp_path, organism, assembly, provider, settings):
    log = plan(tmp_path, organism, **settings)
    release = DB[provider]['release']
    assert f'source={provider} release={release} assembly={assembly}' in log
    archive = f'ftp.ensembl.org/pub/release-{release}' if provider == 'ensembl' else f'ftp.ebi.ac.uk/ensemblgenomes/pub/release-{release}/plants'
    assert f'{archive}/fasta/{organism}/dna/{organism.capitalize()}.{assembly}.dna.toplevel.fa.gz' in log
    assert f'{archive}/gtf/{organism}/{organism.capitalize()}.{assembly}.{release}.gtf.gz' in log
    ref = f'data/ext/ensembl/release-{release}/{organism}/{assembly}'
    versioned_gtf = f'{ref}/anno/{organism}.{assembly}.{release}.gtf'
    assert f'ln -sr {versioned_gtf} {ref}/anno/genes.gtf' in log
    assert_local_build(log, ref)
    assert_gene_metadata(log, ref)
    assert 'rule txgenomics_org_prebuild:' not in log
    assert 'refdata-gex-' not in log


@pytest.mark.parametrize('settings', [{}, {'ref_dir': ''}, {'ref_dir': None}])
def test_vendor_inherits_default_release(tmp_path, settings):
    log = plan(tmp_path, 'mus_musculus', **settings)
    ref = 'data/ext/10xgenomics/release-2024-A/mus_musculus/GRCm39'
    assert 'refdata-gex-GRCm39-2024-A.tar.gz' in log
    assert arguments(log, 'cellranger count ', '--transcriptome') == {ref}
    assert_gene_metadata(log, ref)
    assert 'cellranger_buildref.sh gex ' not in log


@pytest.mark.parametrize('release,organism,assembly,archive_genome', [
    ('2020-A', 'homo_sapiens', 'GRCh38', 'GRCh38'),
    ('2020-A', 'mus_musculus', 'GRCm38', 'mm10'),
    ('2020-A', 'homo_sapiens__mus_musculus', 'GRCh38_GRCm38', 'GRCh38-and-mm10'),
    ('2024-A', 'homo_sapiens', 'GRCh38', 'GRCh38'),
    ('2024-A', 'mus_musculus', 'GRCm39', 'GRCm39'),
    ('2024-A', 'homo_sapiens__mus_musculus', 'GRCh38_GRCm39', 'GRCh38_and_GRCm39'),
])
def test_vendor_bundle_through_reporting(tmp_path, release, organism, assembly, archive_genome):
    log = plan(tmp_path, organism, db={'10xgenomics': {'release': release}})
    ref = f'data/ext/10xgenomics/release-{release}/{organism}/{assembly}'
    url = f'https://cf.10xgenomics.com/supp/cell-exp/refdata-gex-{archive_genome}-{release}.tar.gz'
    download, = [line for line in log.splitlines() if 'curl ' in line and 'refdata-gex-' in line]
    assert url in shlex.split(download)
    assert arguments(download, 'tar ', '-C') == {ref}
    for kind in ['genome', 'gtf']:
        record, = [line for line in log.splitlines() if 'echo ' in line and f'> {ref}/logs/{kind}.log' in line]
        assert f'release-{release},{url},' in record
    assert f'{ref}/genes {ref}/anno/genes.gtf' in log
    assert arguments(log, 'cellranger count ', '--transcriptome') == {ref}
    assert_gene_metadata(log, ref)
    assert 'cellranger_buildref.sh gex ' not in log


def test_direct_bundle_target_rejects_mismatched_assembly(tmp_path):
    organism = 'homo_sapiens__mus_musculus'
    target = f'data/ext/10xgenomics/release-2024-A/{organism}/GRCh38_GRCm38/reference.json'
    log = plan(tmp_path, organism, target, expect_success=False, db={'10xgenomics': {'release': '2024-A'}})
    assert 'GRCh38_GRCm39' in log and 'GRCh38_GRCm38' in log
    assert 'refdata-gex-' not in log


@pytest.mark.parametrize('release', [None, '', 'unknown-release'])
def test_vendor_requires_effective_release(tmp_path, release):
    log = plan(tmp_path, 'homo_sapiens', COUNT_TARGET, expect_success=False, db={'10xgenomics': {'release': release}})
    assert 'homo_sapiens' in log and 'db.10xgenomics.release' in log
    assert 'cellranger_buildref.sh gex ' not in log and 'rule txgenomics_org_prebuild:' not in log


def write_panel(directory, missing=None):
    annotation = ('reporter\tsynthetic\tgene\t1\t4\t.\t+\t.\tgene_id "reporter";\n'
                  'reporter\tsynthetic\ttranscript\t1\t4\t.\t+\t.\tgene_id "reporter"; transcript_id "reporter-1";\n'
                  'reporter\tsynthetic\texon\t1\t4\t.\t+\t.\tgene_id "reporter"; transcript_id "reporter-1";\n')
    files = {'fasta/genome.fa': '>reporter\nATGC\n', 'anno/genes.gtf': annotation}
    for name, text in files.items():
        if name != missing:
            path = directory / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text)


@pytest.mark.parametrize('organism,ref', [('synthetic_organism', 'synthetic_organism'), ('homo_sapiens', 'refs/10xgenomics/panel two')])
def test_project_directory_through_reporting(tmp_path, organism, ref):
    write_panel(tmp_path / ref)
    db = {'10xgenomics': {'release': None}}
    if organism == 'synthetic_organism':
        db.update(ensembl={'release': None}, ensemblgenomes={'release': None})
    log = plan(tmp_path, organism, ref_dir=ref, db=db)
    if organism == ref:
        # The default output directory would collide with the existing panel.
        assert arguments(log, 'cellranger_buildref.sh gex ', '--genome') == {ref}
        output_dir, = arguments(log, 'cellranger_buildref.sh gex ', '--output-dir')
        assert output_dir != ref
    assert_local_build(log, ref)
    assert_gene_metadata(log, ref)
    assert 'refdata-gex-' not in log


@pytest.mark.parametrize('missing', ['fasta/genome.fa', 'anno/genes.gtf'])
def test_project_directory_requires_each_input(tmp_path, missing):
    ref = 'refs/panel-v1'
    write_panel(tmp_path / ref, missing)
    log = plan(tmp_path, 'homo_sapiens', COUNT_TARGET, ref_dir=ref, expect_success=False)
    assert f'{ref}/{missing}' in log
    assert 'cellranger_buildref.sh gex ' not in log


@pytest.mark.parametrize('provider,assembly', [('custom_reference', 'Rtarandus_2.1'), ('ensembl', 'Rtarandus_2.1'), ('custom_reference', 0)])
def test_configured_custom_assembly(tmp_path, provider, assembly):
    db = {'reference_db': provider, 'custom_reference': {'assembly': assembly}}
    log = plan(tmp_path, 'rangifer_tarandus', COUNT_TARGET, db=db)
    assert_local_build(log, f'data/ext/custom_reference/rangifer_tarandus/{assembly}')
    assert arguments(log, 'cellranger_buildref.sh gex ', '--genome') == {str(assembly).replace('.', '_')}
    if provider == 'ensembl':
        assert re.search(r'no hits in ensembl lookup file.*custom_reference', log, re.I)


def test_curated_annotation_at_managed_path_is_authoritative(tmp_path):
    release = DB['ensembl']['release']
    ref = f'cache/ensembl/release-{release}/mus_musculus/GRCm39'
    write_panel(tmp_path / ref)
    # A retained provider GTF is newer than the operator's regular, augmented genes.gtf.
    gtf = tmp_path / ref / 'anno/genes.gtf'
    os.utime(gtf, (100, 100))
    versioned = gtf.with_name(f'mus_musculus.GRCm39.{release}.gtf')
    versioned.write_text('# stock annotation\n')
    log = plan(tmp_path, 'mus_musculus', ext_dir='cache', ref_dir=ref)
    assert 'rule ensembl_symlink_genes:' not in log
    assert str(versioned.relative_to(tmp_path)) not in log
    assert_local_build(log, ref)
    assert_gene_metadata(log, ref)


def test_ensembl_plants_fastq_screen_uses_resolved_release(tmp_path):
    organism = 'arabidopsis_thaliana'
    log = plan(tmp_path, organism, 'data/tmp/singlecell/qc/fastq_screen/libA_screen.txt')
    plant = f"data/ext/ensembl/release-{DB['ensemblgenomes']['release']}/{organism}/TAIR10"
    human = f"data/ext/ensembl/release-{DB['ensembl']['release']}/homo_sapiens/GRCh38"
    for ref in (plant, human):
        assert f'bowtie2-build --threads 1 {ref}/fasta/genome.fa {ref}/index/genome/bowtie2/genome' in log
    assert 'rule singlecell_fastq_screen:' in log
