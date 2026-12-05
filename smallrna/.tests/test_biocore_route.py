"""quant.method: biocore (#624) in dry runs: its steps per sample and per project, the extended genome and features they
read for each organism, the reads they start from, the settings it records, and the settings it does not support."""
import hashlib
import os
import re
import shlex
import shutil
from pathlib import Path

import pytest

from test_quant_methods import ROOT, dry_run, rat, rule_block, settings_of, snakemake


def spikein(**settings):
    return lambda config: config.setdefault('filter', {}).setdefault('spikein', {}).update(settings)


def shell_words(output, rule):
    """The words of the first planned job of a rule, from a dry run printed with -p."""
    line = next(line for line in rule_block(output, rule).splitlines() if line.startswith('Shell command:'))
    return shlex.split(line.split('Shell command:', 1)[1])


@pytest.mark.parametrize('update, genome', [(None, 'release-116/mus_musculus/GRCm39'),
                                            (lambda s: s.update(organism='homo_sapiens'), 'release-116/homo_sapiens/GRCh38'),
                                            (rat, 'release-113/rattus_norvegicus/mRatBN7.2')])
def test_biocore_aligns_each_sample_to_the_extended_genome_and_annotates_with_its_features(tmp_path, update, genome):
    returncode, output = dry_run(tmp_path, 'biocore', update, printshell=True)
    assert returncode == 0, output
    for rule in ('biocore_collapse', 'biocore_align', 'biocore_priority_align', 'biocore_featurecounts', 'biocore_assign'):
        assert output.count('rule {}:'.format(rule)) == 4, rule
    for rule in ('biocore_priority_reference', 'biocore_priority_index', 'biocore_tables', 'biocore_mirgff3'):
        assert output.count('rule {}:'.format(rule)) == 1, rule
    assert 'rule unitas' not in output
    # the isomiRs as mirGFF3 (#628): every sample's assignment, placed on the release's hairpins
    words = shell_words(output, 'biocore_mirgff3')
    assert words[words.index('--samples') + 1:words.index('--features')] == ['SR01', 'SR02', 'SR03', 'SR04']
    release = 'data/ext/mirbase/{}/release-23.1/fasta/'.format(genome.split('/')[1])
    assert words[words.index('--mature') + 1] == release + 'mature.fa' and words[words.index('--hairpins') + 1] == release + 'hairpin.fa'
    assert words[words.index('--release') + 1] == '23.1'
    # the loci per sample, once per sequence in the project's table; the classes in the writer's format v1
    words = shell_words(output, 'biocore_assign')
    assert re.fullmatch(r'data/tmp/smallrna/quant/biocore/SR0\d/loci\.tsv\.gz', words[words.index('--loci') + 1])
    words = shell_words(output, 'biocore_tables')
    assert words[words.index('--loci-table') + 1] == 'data/tmp/smallrna/quant/biocore/loci.tsv.gz'
    assert [words[words.index(o) + 1] for o in ('--ncrna-features', '--ncrna-counts', '--totals')] == [
        'data/tmp/smallrna/quant/biocore/ncrna/' + f for f in ('features.tsv', 'counts.tsv', 'totals.tsv')]
    align = ' '.join(shell_words(output, 'biocore_align'))
    index = re.search(r'-x (\S+)', align).group(1)
    assert re.fullmatch(r'data/ext/ensembl/{}/index/(genome\.extended-trna-rrna\.\w+)/bowtie2/\1'.format(genome), index)
    assert '-f --reorder -k 100 -L 16 -i S,1,0.50' in align
    assert all(index + '.' + suffix in rule_block(output, 'biocore_align')
               for suffix in ('1.bt2', '2.bt2', '3.bt2', '4.bt2', 'rev.1.bt2', 'rev.2.bt2'))
    annotate = ' '.join(shell_words(output, 'biocore_featurecounts'))
    assert '-F SAF -s 1 -O -M -Q 0 -T 1' in annotate and '-R SAM' in annotate
    assert re.search(r'-a data/ext/ensembl/{}/anno/features\.extended-trna-rrna\.mirbase-23\.1\.\w+\.saf '.format(genome), annotate)
    # the priority alignment: every alignment (-a), to the added sequences and windows around the arms of the extended genome
    words = shell_words(output, 'biocore_priority_reference')
    assert re.fullmatch(r'data/ext/ensembl/{}/fasta/genome\.extended-trna-rrna\.\w+\.fa'.format(genome),
                        words[words.index('--fasta') + 1])
    assert words[words.index('--flank') + 1] == '200'
    priority = ' '.join(shell_words(output, 'biocore_priority_align'))
    assert '-f --reorder -a -L 16 -i S,1,0.50 -x data/tmp/smallrna/quant/biocore/priority/priority ' in priority
    assert '-a data/tmp/smallrna/quant/biocore/priority/priority.saf ' in annotate
    words = shell_words(output, 'biocore_assign')
    assert re.fullmatch(r'data/tmp/smallrna/quant/biocore/SR0\d/annotated\.priority\.sam', words[words.index('--priority-sam') + 1])
    assert words[words.index('--classes') + 1].endswith('smallrna/rules/quant/rna_classes.tsv')
    assert words[words.index('--mt-sequence') + 1] == 'MT'
    # the class map and its reader are inputs: an edit of either reassigns the reads
    assert re.search(r'input: .*rna_classes\.tsv, .*scripts/rna_classes\.py', rule_block(output, 'biocore_assign'))


@pytest.mark.parametrize('update, reads', [(None, 'data/tmp/smallrna/filter/cutadapt/SR01_R1.fastq'),
                                           (spikein(ref='smallrna_calibrators', quantifier='bowtie'),
                                            'data/tmp/smallrna/filter/spikein/bowtie/SR01_R1.fastq')])
def test_biocore_collapses_the_filtered_reads(tmp_path, update, reads):
    returncode, output = dry_run(tmp_path, 'biocore', update, printshell=True)
    assert returncode == 0, output
    collapse = [b for b in output.split('rule biocore_collapse:')[1:] if '/SR01/' in b.split('\n', 3)[2]]
    assert collapse and '--fastq {} '.format(reads) in collapse[0]


def test_biocore_stops_for_contaminants_left_to_unitas(tmp_path):
    returncode, output = dry_run(tmp_path, 'biocore',
                                 lambda s: s.setdefault('filter', {}).setdefault('contaminants', {}).update(quantifier='unitas'))
    assert returncode != 0 and 'quant.method: biocore does not quantify contaminants' in output


def test_biocore_estimates_native_spikeins_from_the_reads_with_them(tmp_path):
    returncode, output = dry_run(tmp_path, 'biocore', spikein(ref='smallrna_calibrators', quantifier='native'), printshell=True)
    assert returncode == 0, output
    collapse = [b for b in output.split('rule biocore_collapse:')[1:] if '/SR01/' in b.split('\n', 3)[2]]
    assert '--fastq data/tmp/smallrna/filter/cutadapt/SR01_R1.fastq ' in collapse[0]
    assert output.count('rule biocore_spikein_index:') == 1 and output.count('rule biocore_spikein_align:') == 4
    align = ' '.join(shell_words(output, 'biocore_spikein_align'))
    assert '-f --reorder -a -L 16 -i S,1,0.50 --norc' in align
    assert '-x data/tmp/smallrna/quant/biocore/spikein/spikein ' in align
    words = shell_words(output, 'biocore_assign')
    assert re.fullmatch(r'data/tmp/smallrna/quant/biocore/SR0\d/spikein\.sam', words[words.index('--spikein-sam') + 1])
    words = shell_words(output, 'biocore_tables')
    assert words[words.index('--spikein-fasta') + 1] == 'data/tmp/smallrna/filter/spikein/spikein.fa'
    assert words[words.index('--spikein-counts') + 1] == 'data/tmp/smallrna/quant/biocore/spikein_counts.tsv'
    rows, _ = settings_of(output)['biocore']
    assert dict((f, v) for f, v, _ in rows)['spike-ins'].startswith('estimated: Bowtie 2 ')


def test_biocore_without_native_spikeins_plans_no_spikein_step(tmp_path):
    returncode, output = dry_run(tmp_path, 'biocore', spikein(ref='smallrna_calibrators', quantifier='bowtie'), printshell=True)
    assert returncode == 0, output
    assert 'rule biocore_spikein' not in output and '--spikein-sam' not in output and '--spikein-fasta' not in output
    rows, _ = settings_of(output)['biocore']
    assert dict((f, v) for f, v, _ in rows)['spike-ins'] == 'removed before quantification by bowtie'


def test_biocore_records_its_settings_after_its_mirna_table(tmp_path):
    returncode, output = dry_run(tmp_path, 'biocore', printshell=True)
    assert returncode == 0, output
    rows, words = settings_of(output)['biocore']
    fields = {field: value for field, value, source in rows}
    assert fields['aligner'] == 'Bowtie 2 end to end -f --reorder -k 100 -L 16 -i S,1,0.50'
    assert fields['reference'].startswith('genome.extended-trna-rrna.')
    assert fields['features'].startswith('features.extended-trna-rrna.mirbase-23.1.')
    assert words[words.index('--table') + 1] == 'data/tmp/smallrna/quant/biocore/mir_counts.tsv'


def test_unitas_projects_plan_no_biocore_step(tmp_path):
    returncode, output = dry_run(tmp_path, 'unitas')
    assert returncode == 0, output
    assert 'rule biocore_' not in output



def planned_files(output, rule=None):
    """(inputs, outputs) of every planned job of a rule, or of every planned job, from a dry run's job blocks."""
    inputs, outputs = [], []
    for block in re.split(r'^(?:local)?rule ', output, flags=re.M)[1:]:
        name, _, body = block.partition(':')
        if rule not in (None, name):
            continue
        for line in body.splitlines()[1:]:
            key, _, value = line.strip().partition(': ')
            if key in ('input', 'output'):
                (inputs if key == 'input' else outputs).extend(v.strip() for v in value.split(','))
            elif line and not line.startswith(' '):
                break
    return inputs, outputs



CLASS_FILES = ('smallrna/rules/quant/rna_classes.tsv', 'smallrna/rules/quant/scripts/rna_classes.py')


def classes_id(root):
    """The digest biocore.smk names the class map and its reader by."""
    return hashlib.sha256(b''.join(hashlib.sha256((root / name).read_bytes()).digest() for name in CLASS_FILES)).hexdigest()[:12]


def made_before(project, output, root, before):
    """The project as an earlier run left it: every file of the plan outside the repository, with the time before."""
    for name in sorted(set(sum(planned_files(output), []))):
        if name.startswith(str(root)):
            continue
        path = project / name
        path.parent.mkdir(parents=True, exist_ok=True)
        if not path.exists():
            path.write_text('x\n')
        os.utime(path, (before, before))


def test_a_checkout_of_the_class_map_does_not_rerun_the_assignment_or_the_tables(tmp_path):
    # A checkout gives the class map and its reader the checkout time, later than a project's earlier assignment; the
    # assignment's SAM inputs are temporary, so a rerun would align every sample again (#633). Both rules read them as
    # ancient() inputs, with a digest of their content as a parameter, which only a recorded run compares.
    returncode, output = dry_run(tmp_path, 'biocore')
    assert returncode == 0, output
    for rule in ('biocore_assign', 'biocore_tables'):
        inputs = planned_files(output, rule)[0]
        assert {'rna_classes.tsv', 'rna_classes.py'} <= {Path(path).name for path in inputs if path.startswith(str(ROOT))}
    made_before(tmp_path, output, ROOT, min((ROOT / name).stat().st_mtime for name in CLASS_FILES) - 86400)
    returncode, output = dry_run(tmp_path, 'biocore')
    assert returncode == 0, output
    assert not re.search(r'^(?:local)?rule biocore_', output, flags=re.M), output


@pytest.mark.parametrize('edited', CLASS_FILES)
def test_an_edit_of_the_class_map_or_its_reader_reruns_the_assignment_and_the_tables(tmp_path, edited):
    # Their times are ignored, so an edit reaches both rules only through params.classes_id (#633): in a copy of the
    # repository, a project recorded as done plans both again for changed params. A rerun of the assignment alone would
    # also plan the tables, and Snakemake then names only that reason, so the tables are checked in a plan of their own.
    repo, project = tmp_path / 'repo', tmp_path / 'project'
    shutil.copytree(ROOT, repo, ignore=shutil.ignore_patterns('.git', '.dev', '.snakemake', '__pycache__', '.pytest_cache'))
    dry_run(project, 'biocore')
    (project / 'Snakefile').write_text('configfile: "config.yaml"\npepfile: "pep/pep_config.yaml"\n'
                                       f'include: {str(repo / "smallrna/smallrna.smk")!r}\n')
    returncode, output = dry_run(project, 'biocore')
    assert returncode == 0, output
    plan = output
    targets = {rule: planned_files(plan, rule)[1] for rule in ('biocore_assign', 'biocore_tables')}
    before = min((repo / name).stat().st_mtime for name in CLASS_FILES) - 86400
    made_before(project, plan, repo, before)
    returncode, output = snakemake(project, 'quant_all', '--touch', '--forcerun', 'biocore_assign', 'biocore_tables')
    assert returncode == 0, output
    made_before(project, plan, repo, before)  # the recorded run removed the temporary files its consumers had read
    returncode, output = dry_run(project, 'biocore')
    assert returncode == 0 and not re.search(r'^(?:local)?rule biocore_', output, flags=re.M), output
    path = repo / edited
    old = classes_id(repo)
    path.write_bytes(path.read_bytes() + b'\n')
    change = "Params have changed since last execution: Union of exclusive params before and now across all output: " \
             "before: '{}' now: '{}'".format(old, classes_id(repo))
    for rule in ('biocore_assign', 'biocore_tables'):
        returncode, output = snakemake(project, '-n', *targets[rule], '--allowed-rules', rule)
        assert returncode == 0, output
        reason = next(line for line in rule_block(output, rule).splitlines() if line.strip().startswith('reason:'))
        assert reason.split(':', 1)[1].strip() == change, reason
