"""Spike-in counts per spike-in with bowtie (filter.spikein.quantifier: bowtie, #336): the reference, count tables and
matrix; the route's dry runs, removal of spike-in reads, project FASTA sets and load errors; the spike-ins of the route's
MuData object, exported and delivered (#574); a sample without reads (#637); and read outcomes with bowtie 1.x on
synthetic reads (skipped when bowtie is not on PATH)."""
import importlib.util
import io
import re
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

from test_quant_methods import dry_run, rule_block

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / 'smallrna/rules/filter/scripts/spikein_bowtie.py'
spec = importlib.util.spec_from_file_location('spikein_bowtie', SCRIPT)
spikein = importlib.util.module_from_spec(spec)
spec.loader.exec_module(spikein)

CAL01, CAL02 = 'GTCCCACTCCGTAGATCTGTTC', 'GATGTAACGAGTTGGAATGCAA'  # smallrna_calibrators Cal01, Cal02 (DNA)


# Reference, counts and matrix

def test_reference_combines_sets_as_dna(tmp_path):
    (tmp_path / 'a.fa').write_text('>spikeIn|Cal01 spikeIn 01\nGUCCCACUCCGUAGAUCUGUUC\n')
    (tmp_path / 'b.fa').write_text('>ERCC-00002 x\nacgt\nACGT\n')
    assert spikein.combine([tmp_path / 'a.fa', tmp_path / 'b.fa']) == [('spikeIn|Cal01', CAL01), ('ERCC-00002', 'ACGTACGT')]


@pytest.mark.parametrize('second, message', [('>S1\nACGT\n', 'in both'), (None, 'listed twice')])
def test_reference_names_are_unique(tmp_path, second, message):
    (tmp_path / 'a.fa').write_text('>S1\nACGT\n' + ('>S1 again\nTTTT\n' if second is None else ''))
    paths = [tmp_path / 'a.fa']
    if second:
        (tmp_path / 'b.fa').write_text(second)
        paths.append(tmp_path / 'b.fa')
    with pytest.raises(ValueError, match=message):
        spikein.combine(paths)


def test_counts_list_every_spikein_and_ambiguous_reads():
    hits = io.StringIO('r1\t+\tS1\t0\tACGT\tIIII\t0\n'
                       'r2\t+\tS1\t2\tGT\tII\t0\n'
                       'r3\t+\tS1\t0\tAC\tII\t1\nr3\t+\tS3\t5\tAC\tII\t1\n'   # two spike-ins: ambiguous
                       'r4\t+\tS3\t1\tCC\tII\t1\nr4\t+\tS3\t9\tCC\tII\t1\n')  # twice in one spike-in: counted
    assert spikein.count(['S1', 'S2', 'S3'], hits) == [('S1', 2), ('S2', 0), ('S3', 1), ('__ambiguous', 1)]


@pytest.mark.parametrize('line, message', [('r1\t-\tS1\t0\tACGT\n', 'forward-strand'), ('r1\t+\tS9\t0\tACGT\n', 'not in the spike-in')])
def test_counts_reject_unexpected_alignments(line, message):
    with pytest.raises(ValueError, match=message):
        spikein.count(['S1'], io.StringIO(line))


@pytest.mark.parametrize('log, returncode, message', [
    ('# reads processed: 3\n# reads with at least one reported alignment: 2 (66.67%)\n', 0, ''),
    ('# reads processed: 3\n# reads with at least one reported alignment: 3 (100.00%)\n', 1, '2 reads counted, but bowtie reports 3'),
    ('Warning: something\n', 1, 'not a bowtie log')])
def test_counts_must_add_up_to_bowties_aligned_reads(tmp_path, log, returncode, message):
    """#647 review: reads are told apart by name, so a FASTQ that repeats a name (r1 twice) would count one read for
    two that bowtie removed; the counts stop unless they add up to bowtie's aligned reads."""
    (tmp_path / 'spikein.fa').write_text('>S1\nACGT\n>S2\nTTGG\n')
    (tmp_path / 'x.hits').write_text('r1\t+\tS1\t0\tACGT\tIIII\t0\t\nr1\t+\tS1\t0\tACGT\tIIII\t0\t\nr2\t+\tS2\t0\tTTGG\tIIII\t0\t\n')
    (tmp_path / 'x.log').write_text(log)
    result = subprocess.run([sys.executable, str(SCRIPT), 'counts', '--fasta', str(tmp_path / 'spikein.fa'), '--hits',
                             str(tmp_path / 'x.hits'), '--log', str(tmp_path / 'x.log')], capture_output=True, text=True, timeout=60)
    assert result.returncode == returncode and message in result.stderr, result.stderr


def test_matrix_puts_samples_side_by_side(tmp_path):
    (tmp_path / 'SR01.tsv').write_text('spikein\tcount\nS1\t3\nS2\t0\n__ambiguous\t1\n')
    (tmp_path / 'SR02.tsv').write_text('spikein\tcount\nS1\t0\nS2\t5\n__ambiguous\t0\n')
    assert spikein.matrix([str(tmp_path / 'SR01.tsv'), str(tmp_path / 'SR02.tsv')]) == \
        'spikein\tSR01\tSR02\nS1\t3\t0\nS2\t0\t5\n__ambiguous\t1\t0\n'
    (tmp_path / 'SR03.tsv').write_text('spikein\tcount\nS2\t0\nS1\t3\n__ambiguous\t1\n')
    with pytest.raises(ValueError, match='SR03'):
        spikein.matrix([str(tmp_path / 'SR01.tsv'), str(tmp_path / 'SR03.tsv')])



def test_counts_write_each_read_once_by_its_length(tmp_path):
    """#666: the spike-in reads by length, each read once whatever its alignments, the ambiguous ones included, so they
    add up to the count table (the spike-in row the filter adds to the route's classes)."""
    (tmp_path / 'spikein.fa').write_text('>S1\nACGTACGT\n>S3\nCCCCCCCC\n')
    (tmp_path / 'x.hits').write_text('r1\t+\tS1\t0\tACGT\tIIII\t0\n'
                                     'r2\t+\tS1\t2\tGTACG\tIIIII\t0\n'
                                     'r3\t+\tS1\t0\tACGTA\tIIIII\t1\nr3\t+\tS3\t5\tACGTA\tIIIII\t1\n'  # ambiguous
                                     'r4\t+\tS3\t1\tCCCC\tIIII\t1\nr4\t+\tS3\t3\tCCCC\tIIII\t1\n')  # one spike-in twice
    (tmp_path / 'x.log').write_text('# reads processed: 9\n# reads with at least one reported alignment: 4 (44.44%)\n')
    lengths = tmp_path / 'lengths' / 'x.tsv'
    lengths.parent.mkdir()
    result = subprocess.run([sys.executable, str(SCRIPT), 'counts', '--fasta', str(tmp_path / 'spikein.fa'), '--hits',
                             str(tmp_path / 'x.hits'), '--log', str(tmp_path / 'x.log'), '--lengths', str(lengths)],
                            capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    assert result.stdout == 'spikein\tcount\nS1\t2\nS3\t1\n__ambiguous\t1\n'
    assert lengths.read_text() == 'length\treads\n4\t2\n5\t2\n'
    with pytest.raises(ValueError, match='r1 has sequences of two lengths'):
        spikein.alignments(io.StringIO('r1\t+\tS1\t0\tACGT\tIIII\t0\nr1\t+\tS3\t0\tACG\tIII\t0\n'))


def test_lengths_table_is_the_spikein_row_of_the_writers_length_input(tmp_path):
    """The samples' spike-in lengths in the routes' length format (unitas_ncrna.py --lengths), as the `spike-in` class
    row; a sample without spike-in reads has no rows."""
    sys.path.insert(0, str(ROOT / 'smallrna/rules/quant/scripts'))
    import unitas_ncrna
    assert spikein.LENGTH_COLUMNS == unitas_ncrna.LENGTH_COLUMNS and spikein.SPIKEIN_ROW == unitas_ncrna.SPIKEIN
    (tmp_path / 'SR01.tsv').write_text('length\treads\n18\t3\n22\t5\n')
    (tmp_path / 'SR02.tsv').write_text('length\treads\n')
    assert spikein.length_table([str(tmp_path / 'SR01.tsv'), str(tmp_path / 'SR02.tsv')]) == \
        'sample\tkind\trow\tlength\treads\nSR01\tclass\tspike-in\t18\t3\nSR01\tclass\tspike-in\t22\t5\n'
    with pytest.raises(ValueError, match='sample SR01 twice'):
        spikein.length_table([str(tmp_path / 'SR01.tsv'), str(tmp_path / 'SR01.tsv')])


# The route in the workflow

def spikein_settings(**spikein_config):
    return lambda settings: settings.setdefault('filter', {}).setdefault('spikein', {}).update(spikein_config)


def test_route_counts_every_spikein(tmp_path):
    """filter.spikein.ref alone turns spike-ins on, with the bowtie route as the default quantifier."""
    returncode, output = dry_run(tmp_path, 'unitas', spikein_settings(ref='ERCC92,smallrna_calibrators'),
                                 printshell=True, target='multiqc_report')
    assert returncode == 0, output
    fasta = rule_block(output, 'spikein_bowtie_fasta')
    assert 'data/ext/spikein/fasta/ERCC92.fa data/ext/spikein/fasta/smallrna_calibrators.fa' in fasta
    bowtie = rule_block(output, 'spikein_bowtie')
    assert 'input: data/tmp/smallrna/filter/cutadapt/SR0' in bowtie
    assert re.search(r'bowtie -q -v 0 --norc -a -p \d+ --un data/tmp/smallrna/filter/spikein/bowtie/SR0', bowtie)
    assert 'bowtie-build data/tmp/smallrna/filter/spikein/spikein.fa data/tmp/smallrna/filter/spikein/index/spikein' in output
    assert 'rule spikein_unitas:' not in output and 'rule unitas_extra_reference:' not in output  # UNITAS: no spike-ins
    # the object's spikein modality is bowtie's matrix, whose reads UNITAS never saw; delivered from the export (#574)
    mudata = rule_block(output, 'unitas_mudata')
    assert ('--spikein-counts data/tmp/smallrna/filter/spikein/spikein_counts.tsv --spikein-sets data/ext/spikein/fasta/ERCC92.fa '
            'data/ext/spikein/fasta/smallrna_calibrators.fa --spikein-set-names ERCC92 smallrna_calibrators --spikein-prefiltered') in mudata
    assert '--spikein-lengths data/tmp/smallrna/filter/spikein/spikein_lengths.tsv' in mudata  # their reads by length (#666)
    assert '--spikein-sets' not in rule_block(output, 'unitas_ncrna')
    assert '--spikein-counts data/tmp/smallrna/quant/unitas/export/spikein_counts.tsv' in rule_block(output, 'unitas_export')
    assert 'output: data/tmp/smallrna/bfq/exprs/mir_counts.tsv' in rule_block(output, 'bfq_level2_exprs') and \
        'data/tmp/smallrna/bfq/exprs/spikein_counts.tsv' in rule_block(output, 'bfq_level2_exprs')
    assert 'rule bfq_level2_spikein:' not in output and 'spikein_mqc' not in output  # the report's spike-in columns: gcf_smallrna (#667)


def test_bowtie_removes_spikein_reads_for_every_consumer_and_none_estimates_them(tmp_path):
    """bowtie is a prefilter: UNITAS and miRTrace read the reads without spike-ins, and UNITAS gets no spike-in
    reference."""
    update = spikein_settings(quantifier='bowtie', ref='smallrna_calibrators')
    returncode, output = dry_run(tmp_path, 'unitas', update, printshell=True, target='multiqc_report')
    assert returncode == 0, output
    assert 'input: data/tmp/smallrna/filter/cutadapt/SR0' in rule_block(output, 'spikein_bowtie')
    for rule in ('unitas', 'qc_mirtrace'):
        assert 'data/tmp/smallrna/filter/spikein/bowtie/SR0' in rule_block(output, rule).split('output:', 1)[0], rule
    assert 'rule unitas_extra_reference:' not in output


def test_native_spikeins_reach_only_quantifiers_that_estimate_them(tmp_path):
    """native: UNITAS reads the reads with the spike-ins and estimates them; miRTrace reads the bowtie prefilter's reads
    without spike-ins. The object's spike-ins are UNITAS's own, from its annotation matrices (#574)."""
    update = spikein_settings(quantifier='native', ref='smallrna_calibrators')
    trimmed, without = 'data/tmp/smallrna/filter/cutadapt/SR0', 'data/tmp/smallrna/filter/spikein/bowtie/SR0'
    returncode, output = dry_run(tmp_path, 'unitas', update, printshell=True, target='multiqc_report')
    assert returncode == 0, output
    assert trimmed in rule_block(output, 'unitas').split('output:', 1)[0] and '-refseq' in rule_block(output, 'unitas')
    assert without in rule_block(output, 'qc_mirtrace').split('output:', 1)[0]
    ncrna = rule_block(output, 'unitas_ncrna')
    assert ('--spikein-sets data/ext/spikein/fasta/smallrna_calibrators.fa --spikeins data/tmp/smallrna/quant/unitas/ncrna/spikeins.tsv'
            in ncrna)
    mudata = rule_block(output, 'unitas_mudata')
    assert '--spikein-counts data/tmp/smallrna/quant/unitas/ncrna/spikeins.tsv' in mudata and '--spikein-prefiltered' not in mudata
    assert 'data/tmp/smallrna/bfq/exprs/spikein_counts.tsv' in rule_block(output, 'bfq_level2_exprs')


def test_project_fasta_reaches_every_route_in_dna_letters(tmp_path):
    """A project FASTA (here RNA letters, a space in its name) is used as its DNA copy by the bowtie route and UNITAS;
    the copying command quotes the path and writes DNA."""
    (tmp_path / 'my spikeins.fa').write_text('>Syn1 synthetic\nACGUACGUACGUACGUACGU\n')
    copy = 'data/tmp/smallrna/filter/spikein/sets/custom1.fa'
    for quantifier, method, rule, target in (('bowtie', 'unitas', 'spikein_bowtie_fasta', 'multiqc_report'),
                                             ('native', 'unitas', 'spikein_unitas', 'multiqc_report')):
        returncode, output = dry_run(tmp_path, method, spikein_settings(quantifier=quantifier, ref='smallrna_calibrators,my spikeins.fa'),
                                     printshell=True, target=target)
        assert returncode == 0, output
        block = rule_block(output, rule)
        assert 'data/ext/spikein/fasta/smallrna_calibrators.fa' in block and copy in block and 'my spikeins' not in block, rule
    assert "--spikein-set-names smallrna_calibrators 'my spikeins.fa'" in rule_block(output, 'unitas_mudata')  # named as listed
    command = [line for line in rule_block(output, 'spikein_project_fasta').splitlines() if 'spikein_bowtie.py' in line][0]
    command = command.split('Shell command:', 1)[-1].strip()
    assert "dna 'my spikeins.fa' > " in command
    result = subprocess.run(command.replace(' > ' + copy, ''), shell=True, cwd=tmp_path, capture_output=True, text=True, timeout=60)
    assert result.returncode == 0 and result.stdout == '>Syn1 synthetic\nACGTACGTACGTACGTACGT\n', result.stderr


def test_biocore_delivers_the_filters_spikeins_from_its_object(tmp_path):
    """biocore 2.0 reads the prefilter's reads: its object takes the filter's matrix and adds the spike-in class row
    (#574); the report reads the exported class counts."""
    returncode, output = dry_run(tmp_path, 'biocore', spikein_settings(ref='smallrna_calibrators'), printshell=True, target='multiqc_report')
    assert returncode == 0, output
    mudata = rule_block(output, 'biocore_mudata')
    assert ('--spikein-counts data/tmp/smallrna/filter/spikein/spikein_counts.tsv --spikein-sets data/ext/spikein/fasta/smallrna_calibrators.fa '
            '--spikein-set-names smallrna_calibrators --spikein-prefiltered') in mudata
    assert '--spikein-counts data/tmp/smallrna/quant/biocore/export/spikein_counts.tsv' in rule_block(output, 'biocore_export')
    assert 'data/tmp/smallrna/bfq/exprs/spikein_counts.tsv' in rule_block(output, 'bfq_level2_exprs')


def test_without_spikeins_no_spikein_step_or_argument(tmp_path):
    for method in ('unitas', 'biocore'):
        returncode, output = dry_run(tmp_path / method, method, spikein_settings(ref=None), printshell=True, target='multiqc_report')
        assert returncode == 0, output
        assert 'spikein_bowtie' not in output and '--spikein' not in output


def test_a_sample_without_reads_gets_empty_outputs_without_bowtie(tmp_path):
    """#637: bowtie stops on an empty FASTQ, so a sample without reads after trimming gets no hits, no reads and a log
    that says so; its table has every spike-in at zero."""
    returncode, output = dry_run(tmp_path, 'biocore', spikein_settings(ref='smallrna_calibrators'), printshell=True, target='multiqc_report')
    assert returncode == 0, output
    blocks = [b.split('\nrule ', 1)[0] for b in output.split('rule spikein_bowtie:')[1:]]
    command = next(line for b in blocks for line in b.splitlines() if 'Shell command:' in line and 'cutadapt/SR01_R1.fastq' in line)
    command = command.split('Shell command:', 1)[-1].strip()
    reads = tmp_path / 'data/tmp/smallrna/filter/cutadapt/SR01_R1.fastq'
    reads.parent.mkdir(parents=True, exist_ok=True)
    reads.write_text('')
    (tmp_path / 'data/tmp/smallrna/filter/spikein/bowtie').mkdir(parents=True, exist_ok=True)
    result = subprocess.run(['bash', '-euo', 'pipefail', '-c', command], cwd=tmp_path, capture_output=True, text=True, timeout=60,
                            env={'PATH': '/usr/bin:/bin'})  # no bowtie on PATH: it must not run
    assert result.returncode == 0, result.stderr
    out = tmp_path / 'data/tmp/smallrna/filter/spikein/bowtie'
    assert (out / 'SR01_R1.fastq').read_text() == '' and (out / 'SR01.hits').read_text() == ''
    assert '# reads processed: 0' in (out / 'SR01.log').read_text().splitlines()
    (tmp_path / 'spikein.fa').write_text('>spikeIn|Cal01\n{}\n>spikeIn|Cal02\n{}\n'.format(CAL01, CAL02))
    table = subprocess.run([sys.executable, str(SCRIPT), 'counts', '--fasta', str(tmp_path / 'spikein.fa'), '--hits', str(out / 'SR01.hits'),
                            '--log', str(out / 'SR01.log')], capture_output=True, text=True, timeout=60)
    assert table.stdout == 'spikein\tcount\nspikeIn|Cal01\t0\nspikeIn|Cal02\t0\n__ambiguous\t0\n', table.stderr



def test_disabling_spikeins_with_earlier_outputs_stops_at_load(tmp_path):
    """A rerun with spike-ins switched off stops while the earlier run's spike-in outputs would still be reported
    (the report reads all of bfq/figs) and delivered."""
    outputs = [tmp_path / 'data/tmp/smallrna/bfq/exprs/spikein_counts.tsv']
    returncode, output = dry_run(tmp_path, 'unitas', spikein_settings(ref='ERCC92'), target='multiqc_report')
    assert returncode == 0, output
    for path in outputs:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text('earlier run\n')
    returncode, output = dry_run(tmp_path, 'unitas', spikein_settings(ref='ERCC92'), target='multiqc_report')
    assert returncode == 0, output  # allowed while spike-ins are on
    returncode, output = dry_run(tmp_path, 'unitas', spikein_settings(ref=None), target='multiqc_report')
    assert returncode != 0 and 'spike-in outputs from an earlier run remain' in output, output[-2000:]
    assert all(str(path.relative_to(tmp_path)) in output for path in outputs), output[-2000:]
    for path in outputs:
        path.unlink()
    returncode, output = dry_run(tmp_path, 'unitas', spikein_settings(ref=None), target='multiqc_report')
    assert returncode == 0, output
    assert 'spikein_bowtie' not in output

# Six of the checks (#657): a retired name, the retired filter key even when false, a quantifier without sets, a set that
# is neither gcfdb's nor a file, and the two checks of a FASTA record (bases other than a sequence's, no sequence). Each
# case pays a full dry run.
@pytest.mark.parametrize('spikein_config, message', [
    ({'quantifier': 'unitas', 'ref': 'ERCC92'}, 'filter.spikein.quantifier: unitas is now called native'),
    ({'quantifier': 'native', 'ref': 'ERCC92', 'filter': False}, 'filter.spikein.filter is no longer used'),
    ({'quantifier': 'native', 'ref': None}, 'filter.spikein.quantifier is native but filter.spikein.ref lists no spike-in sets'),
    ({'quantifier': 'bowtie', 'ref': 'missing.fa'}, "'missing.fa' is neither a gcfdb spike-in set"),
    ({'quantifier': 'bowtie', 'ref': 'bad.fa'}, "record 'Syn1' has bases other than A/C/G/T/U"),
    ({'quantifier': 'bowtie', 'ref': 'empty.fa'}, "record 'Syn2' has no sequence")])
def test_invalid_spikein_settings_stop_at_load(tmp_path, spikein_config, message):
    (tmp_path / 'bad.fa').write_text('>Syn1\nACGTNNACGT\n')
    (tmp_path / 'empty.fa').write_text('>Syn1\nACGT\n>Syn2\n')
    returncode, output = dry_run(tmp_path, 'unitas', spikein_settings(**spikein_config))
    assert returncode != 0 and message in output, output[-2000:]


# Read outcomes with bowtie 1.x

def bowtie():
    path, build = shutil.which('bowtie'), shutil.which('bowtie-build')
    return (path, build) if path and build else None


def test_bowtie_counts_exact_forward_pieces_only(tmp_path):
    tools = bowtie()
    if not tools:
        pytest.skip('bowtie and bowtie-build not on PATH')
    (tmp_path / 'cal.fa').write_text('>spikeIn|Cal01 spikeIn 01\n{}\n>spikeIn|Cal02 spikeIn 2\n{}\n'.format(
        CAL01.replace('T', 'U'), CAL02.replace('T', 'U')))
    (tmp_path / 'own.fa').write_text('>Syn1\nAAAACCCCGGGGTTTTACGTAC\n>Syn2\nTTTTCCCCGGGGTTTTACGTAC\n'  # share 18 nt
                                     '>Rep1\nGATCGATCAAGGCCTTGGGGGGATCGATCAAGGCCTTGG\n'          # motif twice
                                     '>Rep2\nTTTTTGATCGATCAAGGCCTTGGCCCCC\n')                    # motif once
    reference = tmp_path / 'spikein.fa'
    reference.write_text(''.join('>{}\n{}\n'.format(n, s) for n, s in spikein.combine([tmp_path / 'cal.fa', tmp_path / 'own.fa'])))
    rc = lambda s: s[::-1].translate(str.maketrans('ACGT', 'TGCA'))
    reads = {'full': CAL01, 'piece': CAL01[2:20], 'cal02': CAL02, 'mismatch': CAL02[:10] + 'C' + CAL02[11:],
             'reverse': rc(CAL01), 'shared': 'CCCCGGGGTTTTACGTAC', 'mirna': 'TAGCTTATCAGACTGATGTTGA',
             'longer': CAL01 + 'AAAA', 'repeated': 'GATCGATCAAGGCCTTGG'}  # twice in Rep1, once in Rep2: ambiguous
    fastq = tmp_path / 'reads.fastq'
    fastq.write_text(''.join('@{}\n{}\n+\n{}\n'.format(name, seq, 'I' * len(seq)) for name, seq in reads.items()))
    subprocess.run([tools[1], str(reference), str(tmp_path / 'idx')], check=True, capture_output=True, timeout=120)
    hits = tmp_path / 'reads.hits'
    with open(hits, 'w') as out:
        result = subprocess.run([tools[0], '-q', '-v', '0', '--norc', '-a', '-p', '1', '--un', str(tmp_path / 'un.fastq'),
                                 str(tmp_path / 'idx'), str(fastq)], stdout=out, stderr=subprocess.PIPE, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    (tmp_path / 'reads.log').write_text(result.stderr)
    table = subprocess.run([sys.executable, str(SCRIPT), 'counts', '--fasta', str(reference), '--hits', str(hits),
                            '--log', str(tmp_path / 'reads.log'), '--lengths', str(tmp_path / 'lengths.tsv')],
                           capture_output=True, text=True, timeout=60)
    assert table.returncode == 0, table.stderr
    # by length (#666): full Cal01 and Cal02 (22), the piece (18), the shared and the repeated pieces (18 each)
    assert (tmp_path / 'lengths.tsv').read_text() == 'length\treads\n18\t3\n22\t2\n'
    assert table.stdout == ('spikein\tcount\nspikeIn|Cal01\t2\nspikeIn|Cal02\t1\nSyn1\t0\nSyn2\t0\nRep1\t0\nRep2\t0\n'
                            '__ambiguous\t2\n')
    unmatched = (tmp_path / 'un.fastq').read_text().splitlines()[0::4]
    assert sorted(unmatched) == ['@longer', '@mirna', '@mismatch', '@reverse']
