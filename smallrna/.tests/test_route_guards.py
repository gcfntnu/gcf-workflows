"""Unsupported small-RNA routes stop at workflow load instead of failing mid-run."""
import os
import re
import shlex
from pathlib import Path
import shutil
import subprocess
import sys

import pytest
import yaml

from test_quant_methods import MIRBASE_GFF_ID, rat, rule_block

ROOT = Path(__file__).resolve().parents[2]


def dry_run(tmp_path, update, printshell=False, target='multiqc_report', dry=True):
    shutil.copytree(ROOT / 'smallrna/.tests', tmp_path, dirs_exist_ok=True,
                    ignore=shutil.ignore_patterns('.snakemake', '__pycache__'))
    settings = yaml.safe_load((tmp_path / 'config.yaml').read_text())
    update(settings)
    (tmp_path / 'config.yaml').write_text(yaml.safe_dump(settings))
    (tmp_path / 'Snakefile').write_text('configfile: "config.yaml"\npepfile: "pep/pep_config.yaml"\n'
                                      f'include: {str(ROOT / "smallrna/smallrna.smk")!r}\n')
    env = {k: v for k, v in os.environ.items() if not k.startswith('GCF_')}
    env.update(TMPDIR=str(tmp_path), XDG_CACHE_HOME=str(tmp_path / '.cache'))
    flags = (['-n'] if dry else []) + (['-p'] if printshell else [])
    result = subprocess.run([str(Path(sys.executable).with_name('snakemake')), *flags, '--cores', '1', target],
                            cwd=tmp_path, env=env, capture_output=True, text=True, timeout=120)
    return result.returncode, result.stdout + result.stderr


def set_aligner(name):
    return lambda settings: settings.setdefault('align', {}).setdefault('genome', {}).update(aligner=name)


def set_dedup(value):
    return lambda settings: settings.setdefault('filter', {}).update(dedup=value)


def test_dedup_true_fails(tmp_path):
    returncode, output = dry_run(tmp_path, set_dedup(True))
    assert returncode != 0
    assert 'filter.dedup: read deduplication is not supported in smallrna' in output


# Small RNA no longer aligns to the genome (#670): a project's align settings from before are ignored.
@pytest.mark.parametrize('update', [set_aligner('bowtie2'), set_dedup(False)], ids=['earlier-align-settings', 'dedup-false'])
def test_supported_settings_plan_delivery(tmp_path, update):
    returncode, output = dry_run(tmp_path, update)
    assert returncode == 0, output
    assert 'rule bfq_level2_exprs:' in output


def set_spikein(ref):
    return lambda settings: settings.setdefault('filter', {}).setdefault('spikein', {}).update(quantifier='native', ref=ref)


@pytest.mark.parametrize('ref, fastas', [('ERCC92,smallrna_calibrators', ['ERCC92.fa', 'smallrna_calibrators.fa']),
                                         ('ERCC92', ['ERCC92.fa']), ('smallrna_calibrators', ['smallrna_calibrators.fa'])])
def test_spikein_sets_select_their_fasta_files(tmp_path, ref, fastas):
    returncode, output = dry_run(tmp_path, set_spikein(ref))
    assert returncode == 0, output
    inputs = output.split('rule spikein_unitas:')[1].split('output:')[0]
    assert sorted(path.rsplit('/', 1)[1] for path in inputs.split('input:')[1].strip().split(', ')) == sorted(fastas)


@pytest.mark.parametrize('ref', ['ercc', 'ERCC92,mirbase'])
def test_unknown_spikein_set_fails(tmp_path, ref):
    returncode, output = dry_run(tmp_path, set_spikein(ref))
    assert returncode != 0
    assert 'filter.spikein.ref: unsupported value' in output


@pytest.mark.parametrize('ref', ['', None])
def test_spikein_quantification_without_sets_fails(tmp_path, ref):
    returncode, output = dry_run(tmp_path, set_spikein(ref))
    assert returncode != 0
    assert 'filter.spikein.ref lists no spike-in sets' in output


def test_default_has_no_spikeins(tmp_path):
    returncode, output = dry_run(tmp_path, lambda settings: None)
    assert returncode == 0, output
    assert 'rule spikein_unitas:' not in output and 'spikein/fasta' not in output
    assert 'spikein_bowtie' not in output and 'filter/spikein' not in output and 'spikein_mqc' not in output


def shell_lines(output, needle):
    return [line for line in output.splitlines() if line.startswith('Shell command:') and needle in line]


def trim_route(kit, quantifier):
    def update(settings):
        settings['libprepkit'] = kit
        trim = settings.setdefault('filter', {}).setdefault('trim', {})
        trim['quantifier'] = quantifier
        if quantifier == 'fastp':  # no kit default since #350: the project sets it
            trim['fastp'] = {'args': '-l 15 -q 15 -u 40 -n 5 -e 0 --low_complexity_filter --complexity_threshold 30'}
    return update


# The default trimming and none at all (#657); fastp's filtered reads are read the same way.
MIRTRACE_ROUTES = [('Bioo Scientific NEXTflex Small RNA-Seq Kit v3', 'cutadapt', 'cutadapt'),
                   ('TruSeq Small RNA Library Prep Kit', 'skip', 'fastq')]


@pytest.mark.parametrize('kit, quantifier, stage', MIRTRACE_ROUTES)
def test_mirtrace_reads_the_filtered_reads_without_trimming(tmp_path, kit, quantifier, stage):
    """miRTrace reads the filtered reads the quantifiers read, with no adapter and protocol illumina (#352)."""
    returncode, output = dry_run(tmp_path, trim_route(kit, quantifier), printshell=True)
    assert returncode == 0, output
    mirtrace_input = rule_block(output, 'qc_mirtrace').split('output:', 1)[0]
    assert all(f'data/tmp/smallrna/filter/{stage}/{sample}_R1.fastq' in mirtrace_input for sample in ['SR01', 'SR02', 'SR03', 'SR04'])
    assert '_R1.fastq.gz' not in mirtrace_input  # not the merged reads
    assert f'input: data/tmp/smallrna/filter/{stage}/SR0' in rule_block(output, 'unitas')  # the quantifiers' reads
    mirtrace = shell_lines(output, 'mirtrace qc ')
    assert len(mirtrace) == 1 and ' -p illumina ' in mirtrace[0] and ' -a ' not in mirtrace[0] and '--force' in mirtrace[0]
    assert 'rule bfq_level2_mirtrace:' in output
    assert 'bfq/logs/mirtrace/mirtrace-stats-mirna-complexity.tsv' in output
    assert any('-m mirtrace' in line for line in shell_lines(output, 'multiqc '))


def test_mirtrace_filter_route_is_rejected(tmp_path):
    returncode, output = dry_run(tmp_path, lambda s: s.setdefault('filter', {}).setdefault('trim', {}).update(quantifier='mirtrace'))
    assert returncode != 0
    assert "filter.trim.quantifier: smallrna supports fastp, cutadapt or skip, got 'mirtrace'" in output


@pytest.mark.parametrize('quantifier, stage', [('fastp', 'fastp'), ('cutadapt', 'cutadapt')])
def test_mirtrace_config_lists_filtered_reads_without_adapter(tmp_path, quantifier, stage):
    update = trim_route('Bioo Scientific NEXTflex Small RNA-Seq Kit v3', quantifier)
    returncode, output = dry_run(tmp_path, update, target='data/tmp/smallrna/qc/mirtrace/mirtrace.config', dry=False)
    assert returncode == 0, output
    rows = [line.split(',') for line in (tmp_path / 'data/tmp/smallrna/qc/mirtrace/mirtrace.config').read_text().splitlines()]
    assert [row[1] for row in rows] == ['SR01', 'SR02', 'SR03', 'SR04']
    assert all(len(row) == 2 and row[0].endswith(f'/filter/{stage}/{row[1]}_R1.fastq') for row in rows)  # no adapter column


def test_report_shows_mirtrace_contamination_and_complexity_only():
    template = yaml.safe_load((ROOT / 'misc/multiqc/multiqc_config-smallrna.yaml').read_text())
    removed = set(template['remove_sections'])
    assert {'mirtrace_qc', 'mirtrace_rna_categories', 'mirtrace_length'} <= removed
    assert not {'mirtrace_contamination_check', 'mirtrace_complexity'} & removed
    assert 'filtered reads used for quantification' in template['section_comments']['mirtrace']


def test_mirtrace_title_is_one_argument_for_several_projects(tmp_path):
    returncode, output = dry_run(tmp_path, lambda s: s.update(project_id=['GCF-0000-006', 'GCF-0000-007']), printshell=True)
    assert returncode == 0, output
    argv = shlex.split(shell_lines(output, 'mirtrace qc ')[0].split('Shell command:', 1)[1])
    title = argv.index('--title')
    assert argv[title + 1] == 'GCF-0000-006,GCF-0000-007'
    assert argv[title + 2] == '-t' and len(argv) == title + 4


@pytest.mark.parametrize('organism', ['danio_rerio', 'human'])
def test_organism_without_unitas_reference_fails(tmp_path, organism):
    returncode, output = dry_run(tmp_path, lambda s: s.update(organism=organism))
    assert returncode != 0
    assert f"UNITAS supports organism homo_sapiens, mus_musculus, rattus_norvegicus, got '{organism}'" in output


def test_unitas_ribosomal_filter_is_rejected(tmp_path):
    returncode, output = dry_run(tmp_path, lambda s: s.setdefault('filter', {}).setdefault('ribosomal', {}).update(quantifier='unitas'))
    assert returncode != 0
    assert "filter.ribosomal.quantifier: smallrna supports only skip, got 'unitas'" in output


def test_unitas_uses_the_container_seqmap_and_writes_nothing_in_the_project_root(tmp_path):
    returncode, output = dry_run(tmp_path, lambda s: None, printshell=True)
    assert returncode == 0, output
    assert 'seqmap' not in output and '.unitas_dummy' not in output
    unitas = shell_lines(output, 'run_unitas.sh')
    assert len(unitas) == 5 and sum('--log data/tmp/smallrna/quant/unitas/logs/SR0' in line for line in unitas) == 4
    # and the run on the dump's matures (#559), its log beside it so no sample's log can share its name
    assert sum('--log data/tmp/smallrna/quant/unitas/low_complexity/unitas.log' in line for line in unitas) == 1


def set_unitas_refseq(spikein, contaminants):
    def update(settings):
        filters = settings.setdefault('filter', {})
        if spikein:
            filters.setdefault('spikein', {}).update(quantifier='native', ref='ERCC92')
        if contaminants:
            filters.setdefault('contaminants', {}).update(quantifier='unitas')
    return update


@pytest.mark.parametrize('spikein, contaminants', [(False, False), (True, False), (False, True), (True, True)],
                         ids=['none', 'spikein', 'contaminants', 'both'])
def test_extra_unitas_reference_only_when_configured(tmp_path, spikein, contaminants):
    returncode, output = dry_run(tmp_path, set_unitas_refseq(spikein, contaminants), printshell=True)
    assert returncode == 0, output
    unitas = shell_lines(output, 'run_unitas.sh')
    # the run on the dump's matures (#559) takes no reference sequences: the low-complexity filter decides before any search
    matures = [line for line in unitas if '/low_complexity/matures.fastq' in line]
    assert len(matures) == 1 and matures[0].rstrip().endswith(' -- -species_miR_only')
    unitas = [line for line in unitas if line not in matures]
    assert len(unitas) == 4
    if not (spikein or contaminants):
        assert 'rule unitas_extra_reference:' not in output
        assert all(line.rstrip().endswith(' -- -species_miR_only') for line in unitas)  # no other species' miRNAs
        return
    refseq = str(tmp_path / 'data/tmp/smallrna/quant/unitas/refseq.fa')
    assert all(line.endswith(f' -- -species_miR_only -refseq {refseq}') for line in unitas)
    concat = shell_lines(output, '> data/tmp/smallrna/quant/unitas/refseq.fa')
    assert len(concat) == 1
    assert ('_spikein_unitas_formatted.fa' in concat[0]) == spikein
    assert ('_contaminants_unitas_formatted.fa' in concat[0]) == contaminants


def test_report_template_orders_sections_and_tables_for_smallrna():
    """#358: section order by the IDs MultiQC reports, cutadapt columns placed as fastp's, its comment, and the
    General Statistics hide. #667: gcf_smallrna after miRTrace, its columns after the filter's, and no UNITAS module
    (gcf_smallrna draws both routes' classes and read lengths); no STAR or Picard (#670)."""
    template = yaml.safe_load((ROOT / 'misc/multiqc/multiqc_config-smallrna.yaml').read_text())
    order = {key: value['order'] for key, value in template['report_section_order'].items()}
    assert order['cutadapt'] == order['fastp'] > order['fastqc_rnaseq'] > order['mirtrace'] > order['gcf_smallrna']
    assert order['gcf_smallrna'] > order['gene_high'] > order['exploratory'] and 'unitas' not in order
    assert not {'star', 'picard'} & set(order) and not {'STAR', 'Picard', 'star'} & set(template['table_columns_placement'])
    small_rna = template['table_columns_placement']['Small RNA']
    assert min(small_rna.values()) > max(template['table_columns_placement']['cutadapt'].values())
    assert list(small_rna) == ['mirna_reads', 'percent_mirna', 'percent_no_annotation', 'mirna_detected_10', 'mirna_detected_3',
                               'percent_top10', 'spikein_reads', 'percent_spikein']
    assert sorted(small_rna.values()) == list(small_rna.values())
    assert 'unitas' not in template['table_columns_visible'] and 'annotations' not in template['remove_sections']
    assert 'star_spliced_reads' not in template['remove_sections']
    assert 'unitas_misc_rna' not in order  # retired with the UNITAS family table (#555)
    assert 'pca' not in order and 'umap' not in order  # the PCA's parent section is `exploratory`
    assert template['table_columns_placement']['cutadapt'] == {k: v for k, v in template['table_columns_placement']['fastp'].items()
                                                               if k in ('before_filtering_total_reads', 'pct_surviving', 'pct_adapter')}
    assert '5′ adapter artefacts' in template['section_comments']['cutadapt']
    assert 'three passes' in template['section_comments']['cutadapt'] and 'Illumina primer' in template['section_comments']['cutadapt'] \
        and 'reagent oligos' in template['section_comments']['cutadapt']
    assert template['table_columns_visible']['Custom content: gcf'] == {'paired_end': False}
    assert 'table_columns_name' not in template


def test_unitas_does_not_require_the_conditional_pirna_file(tmp_path):
    """#371: UNITAS writes unitas.piRcandidates-tails_<species>.txt only when some reads have no annotation (and the dump
    has piRNA clusters), so it is not a declared output; every declared output is one UNITAS always writes."""
    returncode, output = dry_run(tmp_path, lambda settings: None)
    assert returncode == 0, output
    unitas = output.split('rule unitas:')[1].split('\nrule ')[0]
    assert 'unitas.annotation_summary.txt' in unitas and 'piRcandidates' not in unitas


# An explicit null is rejected before the shared Ensembl rules would resolve it (a network request).
@pytest.mark.parametrize('release, shown', [('unset', "'116'"), (None, 'None'), ('109', "'109'")], ids=['default', 'null', '109'])
def test_rat_on_another_ensembl_release_fails_at_load(tmp_path, release, shown):
    def update(settings):
        settings.update(organism='rattus_norvegicus')
        if release != 'unset':
            settings.setdefault('db', {}).setdefault('ensembl', {})['release'] = release
    returncode, output = dry_run(tmp_path, update)
    assert returncode != 0
    assert ("smallrna supports rat (rattus_norvegicus) on Ensembl 113 (mRatBN7.2) only, got db.ensembl.release {}"
            .format(shown)) in output
    assert "Set db.ensembl.release: '113' in the project's config.yaml." in output


def test_unitas_quantifies_only_after_the_dump_checks_even_for_a_count_table_alone(tmp_path):
    """A dump from another Ensembl release must stop the run before UNITAS replaces any per-sample result."""
    returncode, output = dry_run(tmp_path, lambda settings: None, target='unitas_mirtable')
    assert returncode == 0, output
    assert 'rule unitas_reference:' in output
    assert 'reference.tsv' in rule_block(output, 'unitas').split('output:')[0]


def test_rat_on_ensembl_113_plans_mratbn7_references_and_checks_the_unitas_dump(tmp_path):
    returncode, output = dry_run(tmp_path, rat, printshell=True)
    assert returncode == 0, output
    assert 'release-113/rattus_norvegicus/mRatBN7.2/' in output
    assert '--ensembl-release 113 ' in rule_block(output, 'unitas_reference')


def test_rat_places_mirbase_on_its_genome(tmp_path):
    """The placed miRBase annotation (#587): planned for rat on 113, from the genome's Bowtie index and UCSC's rn6-to-rn7
    chain, under the genome's reference directory; the delivery requests it for the matures' genome loci (#556)."""
    returncode, output = dry_run(tmp_path, rat, printshell=True, target='mirbase_genome_gff')
    assert returncode == 0, output
    for rule in ('mirbase_genome_sources', 'mirbase_genome_hits', 'bowtie_index', 'mirbase_gff'):
        assert 'rule {}:'.format(rule) in output, rule
    assert 'bowtie -f -v 2 -a --best --strata ' in rule_block(output, 'mirbase_genome_hits')
    gff = rule_block(output, 'mirbase_genome_gff')
    assert 'release-113/rattus_norvegicus/mRatBN7.2/anno/mirbase-23.1/genes.placed.' in gff
    assert 'rn6ToRn7.over.chain.gz' in gff and '--assembly mRatBN7.2 ' in gff
    returncode, output = dry_run(tmp_path / 'report', rat, printshell=True, target='multiqc_report')
    assert returncode == 0, output
    assert 'rule mirbase_genome_gff:' in output and '/anno/mirbase-23.1/genes.placed.' in rule_block(output, 'mirna_loci')


def test_mouse_has_no_placed_mirbase_annotation(tmp_path):
    returncode, output = dry_run(tmp_path, lambda settings: None, target='mirbase_genome_gff')
    assert returncode != 0
    assert 'mirbase_genome_gff' in output


@pytest.mark.parametrize('update, ref, gtrnadb_set, directory', [
    (lambda settings: None, 'release-116/mus_musculus/GRCm39', 'mm39', 'Mmusc39'),
    (rat, 'release-113/rattus_norvegicus/mRatBN7.2', 'rn7', 'Rnorv7')], ids=['mouse', 'rat'])
def test_gtrnadb_set_follows_the_genome_assembly_only_when_asked(tmp_path, update, ref, gtrnadb_set, directory):
    """The GtRNAdb module (#585): the set of the genome's assembly, downloaded under EXT_DIR/gtrnadb/<set>/ and checked
    against the genome under its reference directory; the delivery does not request it yet."""
    returncode, output = dry_run(tmp_path, update, printshell=True, target='gtrnadb_all')
    assert returncode == 0, output
    assert 'GtRNAdb2/genomes/eukaryota/{}/{}-tRNAs.tar.gz'.format(directory, gtrnadb_set) in rule_block(output, 'gtrnadb_set')
    genome = rule_block(output, 'gtrnadb_genome')
    assert '{}/fasta/genome.fa'.format(ref) in genome and '{}/anno/gtrnadb-{}/trna_genes.bed'.format(ref, gtrnadb_set) in genome
    returncode, output = dry_run(tmp_path / 'report', update, target='multiqc_report')
    assert returncode == 0, output
    assert 'rule gtrnadb' not in output


def human(settings):
    settings.update(organism='homo_sapiens')


@pytest.mark.parametrize('update, ref, source', [
    (human, 'release-116/homo_sapiens/GRCh38', '--seqid KY962518.1 --start 1 --end 13332 '),
    (lambda settings: None, 'release-116/mus_musculus/GRCm39', '--seqid BK000964.3 --start 1 --end 13403 '),
    (rat, 'release-113/rattus_norvegicus/mRatBN7.2', '--seqid 3 --start 2227541 --end 2240998 ')], ids=['human', 'mouse', 'rat'])
def test_rdna_mask_is_planned_on_the_genome_only_when_asked(tmp_path, update, ref, source):
    """The 45S rDNA unit and the genome's copies of it (#585): the unit from its GenBank record (human, mouse) or the
    genome (rat), minimap2 against the genome, the mask with the Ensembl genes it covers, all under the genome's
    reference directory; the delivery does not request it yet."""
    returncode, output = dry_run(tmp_path, update, printshell=True, target='rdna_mask_all')
    assert returncode == 0, output
    assert ('rule rdna_record:' in output) == (update is not rat)
    unit = rule_block(output, 'rdna_unit')
    assert source in unit and '{}/anno/rdna-'.format(ref) in unit
    assert 'minimap2 -t ' in rule_block(output, 'rdna_hits') and ' -c -x asm20 -N 1000 -p 0.01 --secondary=yes ' in output
    assert output.count('rule rdna_hits:') == 3 and output.count('rule rdna_pass_genome:') == 2
    mask = rule_block(output, 'rdna_mask')
    assert '--min-length 1000 --min-identity 0.9 ' in mask and '{}/anno/genes.gtf'.format(ref) in mask
    assert all('/pass{}/hits.paf'.format(n) in mask for n in (1, 2, 3))


@pytest.mark.parametrize('update, ref, gtrnadb_set, release', [
    (human, 'release-116/homo_sapiens/GRCh38', 'hg38', '116'),
    (lambda settings: None, 'release-116/mus_musculus/GRCm39', 'mm39', '116'),
    (rat, 'release-113/rattus_norvegicus/mRatBN7.2', 'rn7', '113')], ids=['human', 'mouse', 'rat'])
def test_extended_genome_is_planned_beside_the_genome_only_when_asked(tmp_path, update, ref, gtrnadb_set, release):
    """The extended genome (#585), laid out as the Ensembl reference: FASTA under fasta/, GTF under anno/, built from
    the genome, its GTF, the rDNA mask and unit and GtRNAdb's genes, and its Bowtie 2 index from the shared rule; the
    delivery does not request it yet."""
    returncode, output = dry_run(tmp_path, update, printshell=True, target='extended_genome_all')
    assert returncode == 0, output
    build = rule_block(output, 'extended_genome')
    for path in ('{}/fasta/genome.fa '.format(ref), '{}/anno/genes.gtf '.format(ref), '/mask.bed ', '/unit.fa ', '/unit.gtf ',
                 '{}/anno/gtrnadb-{}/mature_trnas.fa '.format(ref, gtrnadb_set), '{}/anno/gtrnadb-{}/trna_genes.bed '.format(ref, gtrnadb_set)):
        assert path in build, path
    assert re.search(r'--out-fasta \S*{0}/fasta/genome\.extended-trna-rrna\.([0-9a-f]{{12}})\.fa --out-gtf \S*{0}/anno/genes\.extended-trna-rrna\.\1\.gtf '
                     .format(re.escape(ref)), build)
    assert '--trna-source "GtRNAdb {}" --mt-source "Ensembl {}" '.format(gtrnadb_set, release) in build
    assert re.search(r'bowtie2-build .*{0}/fasta/(genome\.extended-trna-rrna\.[0-9a-f]{{12}})\.fa \S*{0}/index/\1/bowtie2/\1\n'
                     .format(re.escape(ref)), rule_block(output, 'bowtie2_index'))


@pytest.mark.parametrize('update, ref, arms', [
    (human, 'release-116/homo_sapiens/GRCh38', 'mirbase/homo_sapiens/release-23.1/anno/genes.{}.gff3'.format(MIRBASE_GFF_ID)),
    (lambda settings: None, 'release-116/mus_musculus/GRCm39', 'mirbase/mus_musculus/release-23.1/anno/genes.{}.gff3'.format(MIRBASE_GFF_ID)),
    (rat, 'release-113/rattus_norvegicus/mRatBN7.2', 'ensembl/release-113/rattus_norvegicus/mRatBN7.2/anno/mirbase-23.1/genes.placed.')],
    ids=['human', 'mouse', 'rat'])
def test_extended_features_are_planned_beside_the_extended_genome_only_when_asked(tmp_path, update, ref, arms):
    """featureCounts' annotation of the extended genome (#620): built from the extended GTF, miRBase's arms (its corrected
    GFF3 for human and mouse, the placement for rat), the mature FASTA, the genome and the rDNA mask, under the genome's
    anno/ and named after what it annotates; the delivery does not request it yet."""
    returncode, output = dry_run(tmp_path, update, printshell=True, target='extended_features_all')
    assert returncode == 0, output
    build = rule_block(output, 'extended_features')
    assert re.search(r'--gtf \S*{}/anno/genes\.extended-trna-rrna\.[0-9a-f]{{12}}\.gtf '.format(re.escape(ref)), build)
    assert '--arms data/ext/' + arms in build
    assert '/release-23.1/fasta/mature.fa ' in build and '--genome data/ext/ensembl/{}/fasta/genome.fa '.format(ref) in build
    assert re.search(r'--mask \S*{}/anno/rdna-[0-9a-f]{{12}}/mask\.bed '.format(re.escape(ref)), build)
    assert re.search(r'--out-saf \S*{0}/anno/(features\.extended-trna-rrna\.mirbase-23\.1\.[0-9a-f]{{12}})\.saf '
                     r'--out-features \S*{0}/anno/\1\.tsv --out-arms \S*{0}/anno/\1\.arms\.tsv '.format(re.escape(ref)), build)
    assert ('rule mirbase_genome_gff:' in output) == (update is rat)


@pytest.mark.parametrize('update', [human, lambda settings: None, rat], ids=['human', 'mouse', 'rat'])
def test_the_delivery_plans_no_rdna_mask_extended_genome_or_features(tmp_path, update):
    """The three are built only when asked (above): the delivery requests none of them yet, checked in one dry run
    per organism (#657)."""
    returncode, output = dry_run(tmp_path, update, target='multiqc_report')
    assert returncode == 0, output
    assert 'rule rdna' not in output and 'rule extended_genome' not in output and 'rule extended_features' not in output


def test_rat_placement_stops_for_another_mirbase_release(tmp_path):
    """The placement (#587) is checked for miRBase 23.1 only; a request with another release stops before scheduling."""
    def rat_mirbase_22(settings):
        rat(settings)
        settings['db'].setdefault('mirbase', {})['release'] = '22'
    returncode, output = dry_run(tmp_path, rat_mirbase_22, target='mirbase_genome_gff')
    assert returncode != 0
    assert "checked for miRBase 23.1 only, got db.mirbase.release '22'" in output
    # the matures' genome loci need the placement, so a rat project on release 22 stops when its delivery is planned (#642 review)
    returncode, output = dry_run(tmp_path / 'delivery', rat_mirbase_22)
    assert returncode != 0 and "checked for miRBase 23.1 only, got db.mirbase.release '22'" in output
