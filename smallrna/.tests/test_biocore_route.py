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
    for rule in ('biocore_priority_reference', 'biocore_priority_index', 'biocore_tables', 'biocore_mirgff3', 'biocore_mudata', 'mirna_loci'):
        assert output.count('rule {}:'.format(rule)) == 1, rule
    assert 'rule unitas' not in output
    # the isomiRs as mirGFF3 (#628): every sample's assignment, placed on the release's hairpins
    words = shell_words(output, 'biocore_mirgff3')
    assert words[words.index('--samples') + 1:words.index('--features')] == ['SR01', 'SR02', 'SR03', 'SR04']
    release = 'data/ext/mirbase/{}/release-23.1/fasta/'.format(genome.split('/')[1])
    assert words[words.index('--mature') + 1] == release + 'mature.fa' and words[words.index('--hairpins') + 1] == release + 'hairpin.fa'
    assert words[words.index('--release') + 1] == '23.1'
    # with the project's loci table, from which it writes the isomiRs' loci for the object
    assert words[words.index('--loci') + 1] == 'data/tmp/smallrna/quant/biocore/loci.tsv.gz'
    assert words[words.index('--isomir-loci') + 1] == 'data/tmp/smallrna/quant/biocore/isomir_loci.tsv'
    # and the hairpins the reads are placed on (#556)
    assert words[words.index('--hairpin-table') + 1] == 'data/tmp/smallrna/quant/biocore/biocore_hairpins.tsv'
    # the object (#628): the writer on the route's mirGFF3, classes in format v1 and loci, without tRNA fragments
    words = shell_words(output, 'biocore_mudata')
    # with miRBase's confidence classes of the release's hairpins (#694, gcfdb/mirbase_confidence.db)
    confidence = words[words.index('--hairpin-confidence') + 1]
    assert re.fullmatch(r'data/ext/mirbase/{}/release-23\.1/anno/confidence\.[0-9a-f]{{12}}\.tsv'.format(genome.split('/')[1]), confidence)
    assert output.count('rule mirbase_confidence:') == 1
    assert words[2:5] == ['build', '--route', 'biocore'] and words[1].endswith('smallrna/rules/quant/scripts/smallrna_mudata.py')
    assert {words[i]: words[i + 1] for i in range(3, len(words) - 1, 2)} == {
        '--route': 'biocore', '--gff': 'data/tmp/smallrna/quant/biocore/biocore.mirgff3.gff',
        '--features': 'data/tmp/smallrna/quant/biocore/biocore_mirna_features.tsv', '--sample-info': 'data/tmp/sample_info.tsv',
        '--hairpin-table': 'data/tmp/smallrna/quant/biocore/biocore_hairpins.tsv', '--totals': 'data/tmp/smallrna/quant/biocore/ncrna/totals.tsv',
        '--ncrna-features': 'data/tmp/smallrna/quant/biocore/ncrna/features.tsv',
        '--ncrna-counts': 'data/tmp/smallrna/quant/biocore/ncrna/counts.tsv',
        '--loci': 'data/tmp/smallrna/quant/biocore/isomir_loci.tsv', '--reference': 'data/tmp/smallrna/quant/biocore/reference.tsv',
        '--mirna-loci': 'data/tmp/smallrna/quant/biocore/mirna_loci.tsv', '--genome-assembly': genome.split('/')[2],
        '--gene-annotation': 'Ensembl ' + genome.split('/')[0].split('-')[1], '--lengths': 'data/tmp/smallrna/quant/biocore/ncrna/lengths.tsv',
        '--hairpin-confidence': confidence, '--output': 'data/tmp/smallrna/quant/biocore/biocore.h5mu'}
    # the matures' genome loci (#556): miRBase's corrected GFF3, or the placement by sequence for rat, and the GTF
    words = shell_words(output, 'mirna_loci')
    loci = {words[i]: words[i + 1] for i in range(2, len(words) - 1, 2)}
    annotation = (r'data/ext/ensembl/{}/anno/mirbase-23\.1/genes\.placed\.\w+\.gff3'.format(genome) if genome.endswith('mRatBN7.2')
                  else r'data/ext/mirbase/{}/release-23\.1/anno/genes\.\w+\.gff3'.format(genome.split('/')[1]))
    gff = loci.pop('--gff')
    assert re.fullmatch(annotation, gff) and words[1].endswith('smallrna/rules/quant/scripts/mirna_loci.py')
    # the hairpins' annotated loci for reads that run past them (#700): the GFF3 the features' arms come from, read with
    # mirna_loci's rules and assembly (#700 review)
    words = shell_words(output, 'biocore_mirgff3')
    assert words[words.index('--mirbase-gff') + 1] == gff and words[words.index('--assembly') + 1] == loci['--assembly']
    assert loci == {'--features': 'data/tmp/smallrna/quant/biocore/biocore_mirna_features.tsv',
                    '--hairpin-table': 'data/tmp/smallrna/quant/biocore/biocore_hairpins.tsv',
                    '--gtf': 'data/ext/ensembl/{}/anno/genes.gtf'.format(genome), '--assembly': genome.split('/')[2],
                    '--output': 'data/tmp/smallrna/quant/biocore/mirna_loci.tsv'}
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


def test_biocore_exports_the_tables_of_its_object(tmp_path):
    returncode, output = dry_run(tmp_path, 'biocore', printshell=True, target='data/tmp/smallrna/quant/biocore/export/mir_counts.tsv')
    assert returncode == 0, output
    words = shell_words(output, 'biocore_export')
    assert words[2:4] == ['export', 'data/tmp/smallrna/quant/biocore/biocore.h5mu']
    assert [words[words.index(o) + 1] for o in ('--mir-counts', '--mir-features', '--isomir-counts', '--isomir-anno')] == [
        'data/tmp/smallrna/quant/biocore/export/' + f for f in ('mir_counts.tsv', 'mir_features.tsv', 'isomir_counts.tsv',
                                                                'isomir_counts_anno.tsv')]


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


def test_native_spikeins_leave_biocore_on_the_filters_reads_and_counts(tmp_path):
    """#574: native concerns UNITAS alone. The extended genome has no spike-ins, so biocore 2.0 reads the reads after
    the spike-in filter and its object takes the filter's counts, while UNITAS counts its own; both routes run side by
    side (quant_all with both, as the benchmark's projects do)."""
    returncode, output = dry_run(tmp_path, 'unitas,biocore', spikein(ref='smallrna_calibrators', quantifier='native'), printshell=True)
    assert returncode == 0, output
    collapse = [b for b in output.split('rule biocore_collapse:')[1:] if '/SR01/' in b.split('\n', 3)[2]]
    assert collapse and '--fastq data/tmp/smallrna/filter/spikein/bowtie/SR01_R1.fastq ' in collapse[0]
    biocore = rule_block(output, 'biocore_mudata')
    assert '--spikein-counts data/tmp/smallrna/filter/spikein/spikein_counts.tsv' in biocore and '--spikein-prefiltered' in biocore
    assert '--spikein-lengths data/tmp/smallrna/filter/spikein/spikein_lengths.tsv' in biocore  # #666
    unitas = rule_block(output, 'unitas_mudata')
    assert '--spikein-counts data/tmp/smallrna/quant/unitas/ncrna/spikeins.tsv' in unitas and '--spikein-prefiltered' not in unitas
    assert '--spikein-lengths' not in unitas and '--lengths data/tmp/smallrna/quant/unitas/ncrna/lengths.tsv' in unitas


def test_biocore_with_spikeins_has_no_spikein_step_of_its_own(tmp_path):
    returncode, output = dry_run(tmp_path, 'biocore', spikein(ref='smallrna_calibrators', quantifier='bowtie'), printshell=True)
    assert returncode == 0, output
    assert 'spikein' not in ' '.join(re.findall(r'^rule (biocore_\w+):', output, flags=re.M))
    assert '--spikein' not in rule_block(output, 'biocore_assign') + rule_block(output, 'biocore_tables')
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


def test_biocore_plans_its_competing_origin_evidence_only_when_asked_for(tmp_path):
    returncode, output = dry_run(tmp_path, 'biocore')
    assert returncode == 0 and 'rule biocore_competitor' not in output, output  # not in quant_all (#693)
    returncode, output = dry_run(tmp_path, 'biocore', printshell=True, target='biocore_competitors_all')
    assert returncode == 0, output
    assert output.count('rule biocore_competitors:') == 4 and output.count('rule biocore_competitor_summary:') == 1
    # per sample, on the annotated SAMs the assignment reads (#693)
    words = shell_words(output, 'biocore_competitors')
    assert words[1].endswith('smallrna/rules/quant/scripts/biocore_competitors.py') and words[2] == 'evidence'
    base = 'data/tmp/smallrna/quant/biocore/{}/'.format(words[words.index('--sam') + 1].split('/')[-2])
    assert words[words.index('--sam') + 1] == base + 'annotated.sam'
    assert words[words.index('--priority-sam') + 1] == base + 'annotated.priority.sam'
    assert words[words.index('--output') + 1] == base + 'competitors.tsv.gz'
    # per project, on the mirGFF3's shares, the assignments' records and the evidence, with Bowtie 2's cap
    words = shell_words(output, 'biocore_competitor_summary')
    assert words[2] == 'summary' and words[words.index('--gff') + 1] == 'data/tmp/smallrna/quant/biocore/biocore.mirgff3.gff'
    assert words[words.index('--samples') + 1:words.index('--max-records')] == ['SR01', 'SR02', 'SR03', 'SR04']
    assert words[words.index('--max-records') + 1] == '100' and '-k 100' in ' '.join(shell_words(output, 'biocore_align'))
    assert words[words.index('--output') + 1] == 'data/tmp/smallrna/quant/biocore/competitors.tsv'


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


def test_an_edit_of_the_class_map_reruns_the_assignment_and_the_tables(tmp_path):
    # One edit (#657): of the table here, of its reader in test_unitas_mirgff3.py; both enter params.classes_id.
    edited = CLASS_FILES[0]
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
