"""Delivery takes one quantification route (#555): the tables exported from that route's object, the object and the route's
counting settings. quant.method may list both routes for quant_all, but then delivery stops, as it does when bfq/ holds an
earlier delivery of the other route."""
import os
import shlex
from pathlib import Path

import pytest
import yaml

from test_quant_methods import configure, dry_run, rule_block, snakemake

# mirna_loci.tsv: both routes with a miRBase reference (#556), as the fixture's UNITAS dump is
COMMON = ('mir_counts.tsv', 'mir_features.tsv', 'isomir_counts.tsv', 'isomir_counts_anno.tsv', 'class_counts.tsv',
          'ncrna_counts.tsv', 'ncrna_features.tsv', 'misc_rna_families.tsv', 'mirna_loci.tsv')
OWN = {'unitas': ('trf_counts.tsv', 'trf_fragment_counts.tsv', 'trf_fragment_absolute.tsv'), 'biocore': ('isomir_loci.tsv',)}
OTHER = {'unitas': 'biocore', 'biocore': 'unitas'}
QUANT = 'data/tmp/smallrna/quant/'
EXPRS = 'data/tmp/smallrna/bfq/exprs/'


@pytest.mark.parametrize('target', ['bfq_all', 'multiqc_report'])
def test_two_routes_quantify_side_by_side_but_do_not_deliver(tmp_path, target):
    returncode, output = dry_run(tmp_path / 'quant', 'unitas,biocore')
    assert returncode == 0, output
    assert 'rule unitas_mudata:' in output and 'rule biocore_mudata:' in output
    returncode, output = dry_run(tmp_path / 'deliver', 'unitas,biocore', target=target)
    assert returncode != 0
    assert ("delivery takes the tables of one quantification route, but quant.method is 'unitas,biocore': list only the "
            'route to deliver (unitas or biocore)') in output


def test_an_unknown_route_stops_delivery_as_it_stops_quantification(tmp_path):
    returncode, output = dry_run(tmp_path, 'unitas,mirge3', target='multiqc_report')
    assert returncode != 0
    assert 'quant.method: mirge3 is not a quantification route of the smallrna workflow, which has unitas, biocore' in output


@pytest.mark.parametrize('route', ['unitas', 'biocore'])
def test_delivery_takes_the_selected_routes_tables_object_and_settings(tmp_path, route):
    returncode, output = dry_run(tmp_path, route, printshell=True, target='multiqc_report',
                                 update=lambda cfg: cfg.setdefault('docker', {}).update(mirtrace='example.invalid/mirtrace:fixture-revision'))
    assert returncode == 0, output
    version_rule = rule_block(output, 'bfq_level2_report_versions')
    command = shlex.split(version_rule.split('Shell command: ', 1)[1].split('\n\n', 1)[0])
    assert command[:2] == ['printf', '%s']
    assert command[3:] == ['>', 'data/tmp/smallrna/bfq/logs/smallrna_mqc_versions.yml']
    versions = yaml.safe_load(command[2])
    images = yaml.safe_load((Path(__file__).resolve().parents[2] / 'docker.config').read_text())['docker']
    expected = ({'UNITAS': images['unitas']} if route == 'unitas' else
                {'Bowtie 2': images['smallrna_bowtie2'], 'featureCounts': images['smallrna_subread']})
    expected['miRTrace'] = 'example.invalid/mirtrace:fixture-revision'
    assert versions == {('UNITAS' if route == 'unitas' else 'biocore 2.0') + ' (configured images)': expected}
    inputs, outputs = rule_block(output, 'bfq_level2_exprs').split('output:', 1)
    outputs = outputs.split('\n', 1)[0]
    for name in COMMON + OWN[route]:
        assert QUANT + route + '/export/' + name in inputs and EXPRS + name in outputs, name
    for name in OWN[OTHER[route]]:
        assert name not in inputs and name not in outputs, name
    assert QUANT + route + '/' + route + '.h5mu' in inputs and EXPRS + route + '.h5mu' in outputs
    assert QUANT + route + '/settings.tsv' in inputs and EXPRS + 'settings.tsv' in outputs
    for figure in ('bfq_level2_pca', 'bfq_level2_mirna_high'):
        assert QUANT + route + '/' + route + '.h5mu' in rule_block(output, figure).split('output:', 1)[0]
    planned = {line[len('rule '):-1] for line in output.splitlines() if line.startswith('rule ')}
    assert not [rule for rule in planned if rule.startswith(OTHER[route])]
    assert ('bfq_level2_unitas' in planned) == (route == 'unitas')
    assert ('bfq_level2_mirtop' in planned) == (route == 'unitas')  # the fixture's dump is miRBase's
    # no genome alignment, BAM or STAR log (#670)
    assert not planned & {'star_align', 'star_all', 'picard_mark_duplicates', 'bam_namesort', 'bfq_level2_aligned', 'bfq_level2_logs'}
    assert 'bfq/align/' not in output and '.Log.final.out' not in output


# The other route's object, each way, and its log folder, which the guard lists apart from the files (#657); its other
# delivered files are found as its object is.
@pytest.mark.parametrize('route, leftover', [('biocore', 'exprs/unitas.h5mu'), ('biocore', 'logs/unitas/'), ('unitas', 'exprs/biocore.h5mu')])
def test_an_earlier_delivery_of_the_other_route_stops_delivery_not_quantification(tmp_path, route, leftover):
    configure(tmp_path, route)
    path = tmp_path / 'data/tmp/smallrna/bfq' / leftover
    path.parent.mkdir(parents=True, exist_ok=True)
    path.mkdir() if leftover.endswith('/') else path.symlink_to('elsewhere')  # a dangling link counts too
    returncode, output = dry_run(tmp_path, route, target='multiqc_report')
    assert returncode != 0
    assert 'quant.method delivers {}, but bfq/ holds an earlier delivery of another route'.format(route) in output
    assert 'data/tmp/smallrna/bfq/' + leftover.rstrip('/') in output
    returncode, output = dry_run(tmp_path, route)
    assert returncode == 0, output


# Small RNA no longer aligns to the genome (#670): an earlier run's BAM folder, or a STAR log in any sample's log folder
@pytest.mark.parametrize('route, leftover', [('unitas', 'align/'), ('biocore', 'logs/SR01/SR01.Log.final.out')])
def test_an_earlier_runs_alignment_stops_delivery_not_quantification(tmp_path, route, leftover):
    configure(tmp_path, route)
    path = tmp_path / 'data/tmp/smallrna/bfq' / leftover
    path.parent.mkdir(parents=True, exist_ok=True)
    path.mkdir() if leftover.endswith('/') else path.symlink_to('elsewhere')  # a dangling link counts too
    for target in ('bfq_all', 'multiqc_report'):
        returncode, output = dry_run(tmp_path, route, target=target)
        assert returncode != 0, target
        assert 'small RNA no longer aligns to the genome or delivers a BAM (#670)' in output, target
        assert 'data/tmp/smallrna/bfq/' + leftover.rstrip('/') in output, target
    returncode, output = dry_run(tmp_path, route)
    assert returncode == 0, output


# The spike-in custom content (#667): gcf_smallrna shows the spike-in columns now, and an earlier run wrote the file
@pytest.mark.parametrize('route', ['unitas', 'biocore'])
def test_an_earlier_runs_spikein_custom_content_stops_delivery_not_quantification(tmp_path, route):
    configure(tmp_path, route)
    path = tmp_path / 'data/tmp/smallrna/bfq/figs/spikein_mqc.yaml'
    path.parent.mkdir(parents=True)
    path.write_text('id: gcf_spikein\n')
    for target in ('bfq_all', 'multiqc_report'):
        returncode, output = dry_run(tmp_path, route, target=target)
        assert returncode != 0, target
        assert 'which are not links it can remove: data/tmp/smallrna/bfq/figs/spikein_mqc.yaml; move them out of bfq/' in output, target
    returncode, output = dry_run(tmp_path, route)
    assert returncode == 0, output
    assert path.read_text() == 'id: gcf_spikein\n'


def mirgenedb(settings, db='mirgenedb'):
    settings.setdefault('db', {}).setdefault('unitas', {})['mirna_db'] = db


def test_a_mirgenedb_delivery_has_no_genome_loci_and_stops_on_an_earlier_one(tmp_path):
    """#556: a MirGeneDB object has no loci table, so UNITAS exports and delivers none; the table of an earlier miRBase
    run (of either route) in bfq/ stops delivery when it is planned, not quantification."""
    returncode, output = dry_run(tmp_path, 'unitas', mirgenedb, printshell=True, target='multiqc_report')
    assert returncode == 0, output
    assert 'mirna_loci' not in rule_block(output, 'unitas_export') and 'mirna_loci' not in rule_block(output, 'bfq_level2_exprs')
    assert 'rule mirna_loci:' not in output
    loci = tmp_path / 'data/tmp/smallrna/bfq/exprs/mirna_loci.tsv'
    loci.parent.mkdir(parents=True, exist_ok=True)
    loci.symlink_to('../../quant/biocore/export/mirna_loci.tsv')
    returncode, output = dry_run(tmp_path, 'unitas', mirgenedb, target='multiqc_report')
    assert returncode != 0
    assert ('a MirGeneDB delivery has no genome loci of the matures, but bfq/ holds those of an earlier miRBase run, which '
            'would be delivered with it: data/tmp/smallrna/bfq/exprs/mirna_loci.tsv') in output
    returncode, output = dry_run(tmp_path, 'unitas', mirgenedb)
    assert returncode == 0, output
    returncode, output = dry_run(tmp_path, 'unitas', lambda settings: mirgenedb(settings, 'mirbase'), target='multiqc_report')
    assert returncode == 0, output  # miRBase again: delivery replaces the link


def exprs_inputs(work, route):
    """The inputs of bfq_level2_exprs for the route, the object older than the tables exported from it, so only
    bfq_level2_exprs is planned (the route's upstream rules have outputs and no newer inputs)."""
    names = [route + '/' + route + '.h5mu', route + '/settings.tsv'] + [route + '/export/' + name for name in COMMON + OWN[route]]
    for age, name in enumerate(reversed(names), 1):
        path = work / QUANT / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(name + '\n')
        os.utime(path, (path.stat().st_mtime - age, path.stat().st_mtime - age))
    return names


def test_delivery_removes_the_links_of_retired_tables(tmp_path):
    configure(tmp_path, 'unitas')
    exprs_inputs(tmp_path, 'unitas')
    bfq = tmp_path / 'data/tmp/smallrna/bfq'
    retired = [bfq / 'exprs/annotations.tsv', bfq / 'exprs/mirna_low_complexity.tsv', bfq / 'figs/unitas_misc_rna_mqc.yaml']
    for link in retired:
        link.parent.mkdir(parents=True, exist_ok=True)
        link.symlink_to('../../quant/unitas/' + link.name)
    returncode, output = snakemake(tmp_path, 'bfq_level2_exprs')
    assert returncode == 0, output
    assert not any(os.path.lexists(link) for link in retired)
    assert 'removed data/tmp/smallrna/bfq/exprs/annotations.tsv, which is no longer delivered (#555, #667, #696)' in output
    assert 'removed data/tmp/smallrna/bfq/exprs/mirna_low_complexity.tsv, which is no longer delivered (#555, #667, #696)' in output
    for name in COMMON + OWN['unitas'] + ('unitas.h5mu', 'settings.tsv'):
        link = bfq / 'exprs' / name
        assert link.is_symlink() and not os.path.isabs(os.readlink(link)) and link.read_text().endswith(name + '\n'), name


@pytest.mark.parametrize('retired_name', ['isotrf_counts.tsv', 'mirna_low_complexity.tsv'])
def test_a_retired_table_that_is_not_a_link_stops_delivery_before_anything_is_removed(tmp_path, retired_name):
    """#641 review: the check runs when the job is planned, so a retired link beside it stays, and quant_all still plans."""
    configure(tmp_path, 'unitas')
    exprs_inputs(tmp_path, 'unitas')
    exprs = tmp_path / 'data/tmp/smallrna/bfq/exprs'
    exprs.mkdir(parents=True)
    (exprs / retired_name).write_text('edited by hand\n')
    (exprs / 'annotations.tsv').symlink_to('../../quant/unitas/annotations.tsv')
    returncode, output = snakemake(tmp_path, 'bfq_level2_exprs')
    assert returncode != 0
    assert ('bfq/ holds retired files that delivery no longer writes (#555, #667, #696), which are not links it can remove: '
            f'data/tmp/smallrna/bfq/exprs/{retired_name}; move them out of bfq/') in output
    assert (exprs / retired_name).read_text() == 'edited by hand\n' and (exprs / 'annotations.tsv').is_symlink()
    returncode, output = dry_run(tmp_path, 'unitas')
    assert returncode == 0, output


# The report logs (#664): the route's export writes one per sample from the trim route's reports, and delivery links them
# next to each sample's trim report in logs/; with filter.trim.quantifier skip, the reads passed on are counted.
TRIM_REPORT = {'cutadapt': 'cutadapt/{}.json', 'fastp': 'fastp/{}.json', 'skip': 'fastq/{}.reads'}


@pytest.mark.parametrize('route, trim', [('unitas', 'cutadapt'), ('biocore', 'fastp'), ('biocore', 'skip')])
def test_the_export_writes_report_logs_from_the_trim_reports_and_delivery_links_them(tmp_path, route, trim):
    def update(settings):
        settings.setdefault('filter', {}).setdefault('trim', {})['quantifier'] = trim
        if trim == 'fastp':
            settings['filter']['trim']['fastp'] = {'args': '-l 15 -q 15'}
    returncode, output = dry_run(tmp_path, route, update, printshell=True, target='multiqc_report')
    assert returncode == 0, output
    samples = list(yaml.safe_load((tmp_path / 'config.yaml').read_text())['samples'])
    reports = ' '.join('data/tmp/smallrna/filter/' + TRIM_REPORT[trim].format(s) for s in samples)
    logs = [QUANT + route + '/export/multiqc/{}.smallrna.json'.format(s) for s in samples]
    export = rule_block(output, route + '_export')
    assert '--report-logs {}{}/export/multiqc --trim-route {} --trim-reports {} --report-samples {}'.format(
        QUANT, route, trim, reports, ' '.join(samples)) in export
    assert all(log in export.split('output:', 1)[1] for log in logs)
    inputs, outputs = rule_block(output, 'bfq_level2_report_logs').split('output:', 1)
    assert inputs.split('input:', 1)[1].split() == [log + ',' for log in logs[:-1]] + logs[-1:]
    assert outputs.split('\n', 1)[0].split() == ['data/tmp/smallrna/bfq/logs/{0}/{0}.smallrna.json'.format(s) + ',' for s in samples[:-1]] + \
        ['data/tmp/smallrna/bfq/logs/{0}/{0}.smallrna.json'.format(samples[-1])]
    assert ('rule smallrna_untrimmed_read_count:' in output) == (trim == 'skip')
