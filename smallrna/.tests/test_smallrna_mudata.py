"""The smallrna MuData object (#549, smallrna/docs/anndata-contract.md) built from synthetic UNITAS outputs: the layers
as sums of the isomiRs under their rules, the shared sample table, UNITAS's totals reproduced from the object, only
what analysis needs (no provenance), and each validator rule failing. Needs mudata (not in the `scanpy` image yet); skipped without it."""
import collections
import csv
import json
from pathlib import Path
import subprocess
import sys

import pytest

mudata = pytest.importorskip('mudata')
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402

from unitas_fixture import (EVIDENCE_9001, GENOME_ASSEMBLY, H9001, H9003B, HAIRPINS, LET7, OTHER, SAME, SAMPLES, SCRIPTS, SWITCH_LABELS,  # noqa: E402
                            SWITCH_READ, run, run_loci, switch_rows, write_genome, write_route)

sys.path.insert(0, str(SCRIPTS))
import mirgff3  # noqa: E402
import smallrna_mudata  # noqa: E402
from smallrna_mudata import MIRNA_CLASS as MIRNA, _dense  # noqa: E402

FIXTURE_SHEET = Path(__file__).resolve().parent / 'data/tmp/sample_info.tsv'


def write_sheet(path, samples=SAMPLES, drop_r1=False):
    """The workflow fixture's sample sheet with its first rows as `samples`, a column with '/' in its name and gaps in a
    text and a numeric column."""
    with open(FIXTURE_SHEET, newline='') as fh:
        rows = list(csv.reader(fh, delimiter='\t'))
    header, body = rows[0] + ['Ratio 260/280'], [r + ['1.9'] for r in rows[1:len(samples) + 1]]
    for row, sample in zip(body, samples):
        row[0] = sample
    body[1][header.index('Sample_Biosource')] = ''
    body[0][header.index('Ratio 260/280')] = ''
    if drop_r1:
        i = header.index('R1')
        header, body = header[:i] + header[i + 1:], [r[:i] + r[i + 1:] for r in body]
    path.write_text('\n'.join('\t'.join(r) for r in [header] + body) + '\n')


# The writer's input format v1 (#555): (feature_id, class, compartment, gene_id, name), per-sample counts (sample i adds i
# to the first), and tRNA fragments as (feature, type, count, absolute) adding up to their feature.
FEATURES = [('tRNA|tRNA-Glu-CTC-1-1', 'tRNA', 'nuclear', '', 'tRNA-Glu-CTC-1-1', 10.5),
            ('tRNA|tRNA-Gly-GCC-2-1', 'tRNA', 'nuclear', '', 'tRNA-Gly-GCC-2-1', 6),
            ('tRNA|ENSMUSG00000064336', 'tRNA', 'mitochondrial', 'ENSMUSG00000064336', 'mt-Tf', 4.5),
            ('rRNA|45S rDNA', 'rRNA', 'nuclear', '', '45S rDNA', 3),
            ('snoRNA|ENSMUSG00000088185', 'snoRNA', 'nuclear', 'ENSMUSG00000088185', 'Snord15a', 2)]
FRAGMENTS = [('tRNA|tRNA-Glu-CTC-1-1', '5p-tR-half', 8.5, 12), ('tRNA|tRNA-Glu-CTC-1-1', 'tRF-1', 2, 2),
             ('tRNA|tRNA-Gly-GCC-2-1', '3p-CCA-tRF', 6, 6), ('tRNA|ENSMUSG00000064336', 'misc-tRF', 4.5, 9)]
# Classes without features: UNITAS's, then biocore 2.0's (#628) with its own parts of no annotation.
# biocore reads the reads without spike-ins (the shared bowtie prefilter), UNITAS estimates them itself.
OTHER_CLASSES = {'unitas': [('spike-in', '', 4), ('no annotation', 'piRNA cluster', 2), ('no annotation', 'unannotated', 20)],
                 'biocore': [('no annotation', 'no feature', 5), ('no annotation', 'unusable', 1), ('no annotation', 'unaligned', 7)]}
# The project's spike-in sets and the reads on each (#574), adding up to UNITAS's spike-in row: a calibrator's name has
# `|`, as gcfdb's do, and U letters, read as DNA; an IUPAC code, as ERCC92's ERCC-00138 has (#681); a read on two
# spike-ins is __ambiguous.
SPIKEIN_SETS = (('ERCC92', '>ERCC-00002 a description\nACGTACGTAC\nGTACGT\n>ERCC-00003\nTTGGYTGG\n'),
                ('calibrators.fa', '>spikeIn|Cal01 spikeIn 01\nGUCCCACUCCGUAGAUCUGUUC\n'))
SPIKEINS = [('ERCC-00002', 1), ('ERCC-00003', 0), ('spikeIn|Cal01', 2.5), ('__ambiguous', 0.5)]


def write_spikeins(base, samples=SAMPLES, rows=SPIKEINS):
    """The spike-in sets as (set, FASTA) and the table of their reads, the same in every sample."""
    sets = []
    for i, (label, text) in enumerate(SPIKEIN_SETS):
        sets.append((label, base / 'set{}.fa'.format(i)))
        sets[-1][1].write_text(text)
    (base / 'spikeins.tsv').write_text('\n'.join(['\t'.join(['spikein'] + list(samples))] + [
        '\t'.join([name] + [mirgff3.number(n)] * len(samples)) for name, n in rows]) + '\n')
    return dict(spikein_counts=base / 'spikeins.tsv', spikein_set=sets)


def write_v1(base, route='unitas', samples=SAMPLES, features=FEATURES):
    """The route's classes, ncRNA features and (UNITAS) tRNA fragments, each sample's miRNA class its miRNA reads in the
    mirGFF3. The snoRNA feature has reads in the first sample only."""
    _, gff_samples, rows = mirgff3.read(base / 'unitas.mirgff3.gff')
    mirna = {s: sum(r['counts'].get(j, 0) for r in rows) for j, s in enumerate(gff_samples)}
    counts = {s: {f[0]: f[5] + (i if k == 0 else 0) for k, f in enumerate(features) if not (f[1] == 'snoRNA' and i)}
              for i, s in enumerate(samples)}
    lines = ['sample\tclass\tpart\tcount']
    for s in samples:
        by_class = collections.Counter()
        for f in features:
            by_class[(f[1], f[2])] += counts[s].get(f[0], 0)
        class_rows = [(MIRNA, '', mirna[s])] + [(c, p, n) for (c, p), n in by_class.items()] + OTHER_CLASSES[route]
        lines += ['{}\t{}\t{}\t{}'.format(s, c, p, mirgff3.number(n)) for c, p, n in class_rows]
    (base / 'totals.tsv').write_text('\n'.join(lines) + '\n')
    (base / 'features.tsv').write_text('\n'.join(['feature_id\tclass\tcompartment\tgene_id\tname'] + ['\t'.join(f[:5]) for f in features]) + '\n')
    (base / 'counts.tsv').write_text('\n'.join(['sample\tfeature_id\tcount'] + [
        '{}\t{}\t{}'.format(s, f, mirgff3.number(n)) for s in samples for f, n in counts[s].items()]) + '\n')
    trf = None
    if route == 'unitas':
        trf = base / 'trf.tsv'
        trf.write_text('\n'.join(['sample\tfeature_id\tfragment_type\tcount\tabsolute'] + [
            '{}\t{}\t{}\t{}\t{}'.format(s, f, t, mirgff3.number(n + (i if k == 0 else 0)), mirgff3.number(a + (i if k == 0 else 0)))
            for i, s in enumerate(samples) for k, (f, t, n, a) in enumerate(FRAGMENTS)]) + '\n')
    spikeins = write_spikeins(base, samples) if route == 'unitas' else {}
    return dict(totals=base / 'totals.tsv', ncrna_features=base / 'features.tsv', ncrna_counts=base / 'counts.tsv', trf=trf, **spikeins)


def inputs(base, extra=(), per_sample=None, labels=None, route='unitas', features=FEATURES):
    tables = write_route(base, extra=extra, per_sample=per_sample, labels=labels)
    result = run(base, tables)
    assert result.returncode == 0, result.stderr
    write_sheet(base / 'sample_info.tsv')
    write_genome(base)
    loci = run_loci(base)
    assert loci.returncode == 0, loci.stderr
    return dict(gff=base / 'unitas.mirgff3.gff', features=base / 'unitas_mirna_features.tsv', sample_info=base / 'sample_info.tsv',
                reference=base / 'reference.tsv', hairpin_table=base / 'unitas_hairpins.tsv', mirna_loci=base / 'mirna_loci.tsv',
                genome_assembly=GENOME_ASSEMBLY, gene_annotation=GENE_ANNOTATION, **write_v1(base, route, features=features))


BUILD_ARGS = ('gff', 'features', 'sample_info', 'totals', 'ncrna_features', 'ncrna_counts', 'trf', 'reference')
GENE_ANNOTATION = 'Ensembl 116'


def build_object(files, route='unitas'):
    return smallrna_mudata.build(*(None if files[k] is None else str(files[k]) for k in BUILD_ARGS), route, hairpins=str(files['hairpin_table']),
                                 mirna_loci=str(files['mirna_loci']), genome=(files['genome_assembly'], files['gene_annotation']),
                                 spikein_counts=files.get('spikein_counts'), spikein_sets=[(k, str(v)) for k, v in files.get('spikein_set', [])],
                                 spikein_prefiltered=files.get('spikein_prefiltered', False),
                                 lengths=files.get('lengths'), spikein_lengths=files.get('spikein_lengths'))


def build_cli(files, output, **override):
    args = dict({k.replace('_', '-'): v for k, v in files.items() if v is not None}, route='unitas', output=str(output))
    args.update(override)
    cmd = [sys.executable, str(SCRIPTS / 'smallrna_mudata.py'), 'build']
    for k, v in args.items():
        if k == 'spikein-set':  # [(name, FASTA)]
            cmd += ['--spikein-sets'] + [str(path) for _, path in v] + ['--spikein-set-names'] + [name for name, _ in v]
        elif k == 'spikein-prefiltered':
            cmd += ['--spikein-prefiltered'] if v else []
        else:
            cmd += ['--' + k] + ([str(x) for x in v] if isinstance(v, list) else [str(v)])
    return subprocess.run(cmd, capture_output=True, text=True)


@pytest.fixture(scope='module')
def built(tmp_path_factory):
    base = tmp_path_factory.mktemp('route')
    files = inputs(base)
    result = build_cli(files, base / 'unitas.h5mu')
    assert result.returncode == 0, result.stderr
    return base, mudata.read_h5mu(base / 'unitas.h5mu')


@pytest.fixture
def fresh(tmp_path):
    files = inputs(tmp_path)
    mdata = build_object(files)
    assert smallrna_mudata.check(mdata) == []
    return mdata


def test_the_object_has_its_modalities_over_one_sample_table(built):
    base, mdata = built
    assert list(mdata.mod) == ['mirna', 'isomir', 'classes', 'ncrna', 'trf', 'spikein'] and list(mdata.obs_names) == SAMPLES
    mirna, isomir = mdata.mod['mirna'], mdata.mod['isomir']
    assert mirna.X.dtype == np.float64 and isomir.X.dtype == np.float64 and sp.issparse(isomir.X)
    assert list(mirna.var_names) == pd.read_csv(base / 'unitas_mirna_features.tsv', sep='\t')['mirna_id'].tolist()
    assert smallrna_mudata.check(mdata) == []
    result = subprocess.run([sys.executable, str(SCRIPTS / 'smallrna_mudata.py'), 'validate', str(base / 'unitas.h5mu')],
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


def test_layers_count_each_miRNA_under_its_rule(built):
    _, mdata = built
    mirna = mdata.mod['mirna']
    let7 = {layer: mirna[:, 'let-7z-5p'].layers[layer].ravel().tolist() for layer in ('canonical', 'templated', 'templated_tails', 'all_forms')}
    # canonical 7; the 5' trimmed read named after hairpin let-7z-1 4; the tailed reads 3; per sample S2 doubles
    assert let7 == {'canonical': [7, 14], 'templated': [11, 22], 'templated_tails': [14, 28], 'all_forms': [14, 28]}
    substituted = mirna[:, 'miR-9002-5p']
    assert substituted.layers['templated_tails'].ravel().tolist() == [0, 0] and substituted.layers['all_forms'].ravel().tolist() == [1.5, 3]
    arm = mirna[:, 'miR-9001-3p']
    assert arm.var['kind'].tolist() == ['arm'] and arm.layers['all_forms'].ravel().tolist() == [2, 2]
    assert arm.layers['templated_tails'].ravel().tolist() == [0, 0]
    np.testing.assert_array_equal(np.asarray(mirna.X), np.asarray(mirna.layers['templated_tails']))
    assert mdata.uns['mirna_default_layer'] == 'templated_tails' and set(mdata.uns['mirna_layers']) == set(mirna.layers.keys()) - {None}
    assert mirna[:, 'miR-9003a-3p'].var['counted_in'].tolist() == ['none']
    # identical mature sequences count as one: a read named after miR-9003a-3p is counted on miR-9003b-3p
    assert np.asarray(mirna[:, 'miR-9003a-3p'].layers['all_forms']).ravel().tolist() == [0, 0]
    assert np.asarray(mirna[:, 'miR-9003b-3p'].layers['all_forms']).ravel().tolist() == [7, 13]


def test_isomir_annotation_is_typed_and_keyed_by_read_and_mirna(built):
    _, mdata = built
    var = mdata.mod['isomir'].var
    unplaced = (var['placement'] != 'placed').to_numpy()
    fields = list(smallrna_mudata.VARIANT_FIELDS)
    assert not var.drop(columns=fields).isna().any().any()
    # the variant fields are missing exactly on the rows without placement
    assert var.loc[unplaced, fields].isna().all().all() and not var.loc[~unplaced, fields].isna().any().any()
    assert '{}|let-7z-5p'.format(LET7) in var.index and '{}|miR-9001-3p'.format(H9001[60:81]) in var.index
    for column in ('hits', 'start', 'end'):
        assert var[column].dtype == np.int64, column
    for column in ('iso_5p', 'iso_3p', 'iso_add3p', 'iso_snv', 'iso_snv_pos'):
        assert var[column].dtype == 'Int64', column
    assert var['weight'].dtype == np.float64
    row = var.loc['{}|let-7z-5p'.format(LET7[1:])]
    assert (row['iso_5p'], row['placement'], row['hits']) == (1, 'placed', 1)


def test_a_filter_on_the_variant_fields_cannot_take_an_unplaced_read_for_the_mature(built):
    """#549: an unplaced read (here on an arm without a mature) has missing variant fields, not the mature's zeros."""
    _, mdata = built
    var = mdata.mod['isomir'].var
    arm = var.loc['{}|miR-9001-3p'.format(H9001[60:81])]
    assert arm['placement'] == 'no_mature' and pd.isna(arm['iso_5p']) and pd.isna(arm['variant'])
    looks_canonical = ((var['iso_5p'] == 0) & (var['iso_3p'] == 0) & (var['iso_add3p'] == 0) & (var['iso_snv'] == 0)).fillna(False)
    assert set(var.loc[looks_canonical.to_numpy(dtype=bool), 'placement']) == {'placed'}
    assert (var.loc[looks_canonical.to_numpy(dtype=bool), 'variant'] == 'NA').all()


def test_counted_in_marks_where_a_feature_can_have_counts(built):
    """#549: all layers; only all_forms (an arm feature); none (an identical sequence counted under another name)."""
    _, mdata = built
    counted = mdata.mod['mirna'].var['counted_in']
    assert (counted['let-7z-5p'], counted['miR-9001-3p'], counted['miR-9003a-3p'], counted['miR-9003b-3p']) == ('all', 'all_forms', 'none', 'all')
    mirna = mdata.mod['mirna']
    for name in counted.index[counted == 'none']:
        assert all(np.asarray(mirna[:, name].layers[layer]).sum() == 0 for layer in mirna.layers.keys() if layer is not None), name
    for name in counted.index[counted == 'all_forms']:
        assert np.asarray(mirna[:, name].layers['templated_tails']).sum() == 0, name


def test_column_names_hdf5_or_anndata_cannot_hold_are_escaped_and_mapped_back():
    """common/scripts/sample_sheet.py, shared with the bulk writer: `/` and `%`, and anndata's reserved `_index`."""
    frame = pd.DataFrame(columns=['Ratio 260/280', '50%', '_index', 'index', 'Source'])
    assert smallrna_mudata.encode_column_names(frame) == {'Ratio 260%2F280': 'Ratio 260/280', '50%25': '50%', '%5Findex': '_index'}
    assert list(frame.columns) == ['Ratio 260%2F280', '50%25', '%5Findex', 'index', 'Source']


def test_samples_carry_the_sheet_and_library_sizes_come_from_the_classes(built):
    """#549: the sample sheet's design columns, not its file columns. No library sizes in obs (#555): they are sums of
    the classes at analysis time, as the contract's recipe takes them."""
    base, mdata = built
    obs = mdata.obs
    assert obs.loc['S2', 'Sample_Biosource'] == '' and obs.loc['S1', 'Ratio 260%2F280'] == '' and obs.loc['S2', 'Ratio 260%2F280'] == '1.9'
    assert dict(mdata.uns['obs_column_names']) == {'Ratio 260%2F280': 'Ratio 260/280'}
    assert obs.loc['S1', 'External_ID'] == '100001' and not {'R1', 'paired_end', 'n_fastq'} & set(obs.columns)
    assert not [c for c in obs.columns if c.startswith('libsize')]
    classes = mdata.mod['classes']
    mir_counts = pd.read_csv(base / 'mir_counts.tsv', sep='\t', index_col=0)
    mir = _dense(classes[:, classes.var['class'] == 'miRNA'].X).sum(axis=1)
    np.testing.assert_allclose(mir, mir_counts.sum().to_numpy())
    # every read of totals.tsv; without the reads on no annotation
    total = _dense(classes.X).sum(axis=1)
    annotated = _dense(classes[:, ~classes.var['class'].isin(['no annotation'])].X).sum(axis=1)
    assert (total - mir).tolist() == [52, 51] and (annotated - mir).tolist() == [30, 29]
    alone = mudata.read_h5ad(base / 'unitas.h5mu', 'mirna')
    assert list(alone.obs.columns) == list(obs.columns)


def test_the_object_holds_what_analysis_needs_and_no_provenance(built):
    """#549: the miRNA reference and the layer rules; provenance and QC (images, commits, files, filter reports, the
    route's own names and hits) are recorded elsewhere."""
    _, mdata = built
    assert set(mdata.uns) == {'contract', 'route', 'reference', 'mirna_layers', 'mirna_default_layer', 'placement_window', 'obs_column_names'}
    assert mdata.uns['route'] == 'unitas' and mdata.uns['contract']['version'] == '3'
    assert dict(mdata.uns['reference']) == {'mirna_database': 'mirbase', 'mirna_release': '22', 'genome_assembly': GENOME_ASSEMBLY,
                                            'gene_annotation': GENE_ANNOTATION}
    # the shared obsm holds only mudata's own masks of which samples each modality has
    assert set(mdata.obsm) == set(mdata.mod) and all(len(m.obsm) == 0 for m in mdata.mod.values())
    assert list(mdata.mod['mirna'].var.columns) == list(smallrna_mudata.MIRNA_COLUMNS) + list(smallrna_mudata.GEOMETRY_COLUMNS)
    assert set(mdata.mod['mirna'].uns) == {'hairpins', 'mirna_loci'}
    assert 'accession' in mdata.mod['mirna'].var.columns and 'route_reads' not in mdata.mod['mirna'].var.columns
    assert not {'route_name', 'route_hits', 'cigar'} & set(mdata.mod['isomir'].var.columns)


def test_classes_ncrna_and_trf_hold_the_routes_v1_tables(built):
    """#555: the classes as the route's totals, a row per class and part; the ncRNA features with their counts; the
    tRNA fragments with their shares in X and each read in full in layers['absolute']."""
    _, mdata = built
    classes, ncrna, trf = mdata.mod['classes'], mdata.mod['ncrna'], mdata.mod['trf']
    assert list(classes.var_names) == ['miRNA', 'tRNA|nuclear', 'tRNA|mitochondrial', 'rRNA|nuclear', 'snoRNA|nuclear', 'spike-in',
                                       'no annotation|piRNA cluster', 'no annotation|unannotated']
    assert classes.var.loc['no annotation|unannotated', 'part'] == 'unannotated' and classes.var.loc['spike-in', 'part'] == ''
    assert _dense(classes[:, 'tRNA|nuclear'].X).ravel().tolist() == [16.5, 17.5]
    assert _dense(classes[:, 'snoRNA|nuclear'].X).ravel().tolist() == [2, 0]  # a row in every sample, zero included
    assert list(ncrna.var_names) == [f[0] for f in FEATURES] and sp.issparse(ncrna.X)
    assert ncrna.var.loc['rRNA|45S rDNA', 'gene_id'] == '' and ncrna.var.loc['tRNA|ENSMUSG00000064336', 'compartment'] == 'mitochondrial'
    assert _dense(ncrna[:, 'tRNA|tRNA-Glu-CTC-1-1'].X).ravel().tolist() == [10.5, 11.5]
    assert list(trf.var_names) == ['tRNA|tRNA-Glu-CTC-1-1|5p-tR-half', 'tRNA|tRNA-Glu-CTC-1-1|tRF-1', 'tRNA|tRNA-Gly-GCC-2-1|3p-CCA-tRF',
                                   'tRNA|ENSMUSG00000064336|misc-tRF']
    assert trf.var['ncrna'].tolist()[0] == 'tRNA|tRNA-Glu-CTC-1-1' and trf.var['fragment_type'].tolist()[0] == '5p-tR-half'
    assert _dense(trf.X)[0].tolist() == [8.5, 2, 6, 4.5] and _dense(trf.layers['absolute'])[0].tolist() == [12, 2, 6, 9]
    assert smallrna_mudata.check(mdata) == []


def test_a_biocore_shaped_route_has_no_trf_and_its_own_parts(tmp_path):
    """#628: biocore 2.0's v1 tables, without tRNA fragments, with its own parts of no annotation;
    and several counted matures of one sequence (each counted, shared by #554)."""
    files = inputs(tmp_path, route='biocore')
    assert files['trf'] is None
    mdata = build_object(files, route='biocore')
    assert list(mdata.mod) == ['mirna', 'isomir', 'classes', 'ncrna'] and smallrna_mudata.check(mdata) == []
    classes = mdata.mod['classes']
    mir = _dense(classes[:, 'miRNA'].X).ravel()
    assert (_dense(classes.X).sum(axis=1) - mir).tolist() == [39, 38]
    assert 'no annotation|unaligned' in mdata.mod['classes'].var_names
    both = ['all' if n == 'miR-9003a-3p' else c for n, c in mdata.mod['mirna'].var['counted_in'].items()]
    set_var(mdata, 'mirna', 'counted_in', both)
    assert 'exactly one counted member' not in ' | '.join(smallrna_mudata.check(mdata))
    mdata.uns['route'] = 'unitas'
    assert 'exactly one counted member' in ' | '.join(smallrna_mudata.check(mdata))


def test_the_spikein_modality_is_the_routes_spikein_reads(built, tmp_path):
    """#574: a feature per spike-in of the sets, named as the bowtie filter names them, with its set and its sequence in
    DNA letters, then __ambiguous; counted by the route (UNITAS), adding up to its spike-in row; exported as
    spikein_counts.tsv in the bowtie filter's layout."""
    base, mdata = built
    spikein = mdata.mod['spikein']
    assert list(spikein.var_names) == [n for n, _ in SPIKEINS] and spikein.uns['counted_by'] == 'route'
    assert spikein.var['set'].astype(str).tolist() == ['ERCC92', 'ERCC92', 'calibrators.fa', '']
    assert spikein.var['sequence'].astype(str).tolist() == ['ACGTACGTACGTACGT', 'TTGGYTGG', 'GTCCCACTCCGTAGATCTGTTC', '']
    assert _dense(spikein.X).tolist() == [[n for _, n in SPIKEINS]] * len(SAMPLES)
    assert _dense(mdata.mod['classes'][:, 'spike-in'].X).ravel().tolist() == [4] * len(SAMPLES)
    result, out = export_cli(base / 'unitas.h5mu', tmp_path, spikein_counts=True)
    assert result.returncode == 0, result.stderr
    assert out['spikein_counts'].read_text() == '\n'.join(['spikein\t' + '\t'.join(SAMPLES)] + [
        '\t'.join([n] + [mirgff3.number(c)] * len(SAMPLES)) for n, c in SPIKEINS]) + '\n'


def test_spikeins_removed_before_the_route_add_their_class_row(tmp_path):
    """#574: biocore 2.0 reads the reads after the bowtie spike-in filter, so its totals lack the spike-ins; with
    --spikein-prefiltered the writer adds their row before no annotation, from the filter's table, and the object has
    the spikein modality without trf. Totals that have the row already stop it."""
    files = dict(inputs(tmp_path, route='biocore'), **write_spikeins(tmp_path), spikein_prefiltered=True)
    result = build_cli(files, tmp_path / 'biocore.h5mu', route='biocore')
    assert result.returncode == 0, result.stderr
    mdata = mudata.read_h5mu(tmp_path / 'biocore.h5mu')
    assert list(mdata.mod) == ['mirna', 'isomir', 'classes', 'ncrna', 'spikein'] and smallrna_mudata.check(mdata) == []
    names = list(mdata.mod['classes'].var_names)
    assert names[names.index('spike-in') + 1] == 'no annotation|no feature' and mdata.mod['spikein'].uns['counted_by'] == 'spike-in filter'
    assert _dense(mdata.mod['classes'][:, 'spike-in'].X).ravel().tolist() == [4] * len(SAMPLES)
    unitas = dict(inputs(tmp_path / 'u'), spikein_prefiltered=True)
    result = build_cli(unitas, tmp_path / 'u.h5mu')
    assert result.returncode != 0 and 'a spike-in row, but the spike-ins were counted before the route' in result.stderr


@pytest.mark.parametrize('change, message', [
    (lambda files, base: files.pop('spikein_set'), '--spikein-counts needs --spikein-sets'),
    (lambda files, base: files.update(spikein_set=files['spikein_set'][::-1]), 'the rows must be the spike-ins of the sets in their order'),
    (lambda files, base: (base / 'spikeins.tsv').write_text((base / 'spikeins.tsv').read_text().replace('__ambiguous', '__other')),
     'the rows must be the spike-ins of the sets in their order, then __ambiguous'),
    (lambda files, base: (base / 'spikeins.tsv').write_text((base / 'spikeins.tsv').read_text().replace('spikein\t', 'spikein\tS0\t', 1)
                                                            .replace('\n', '\t0\n').replace('\t0\n', '\n', 1)), "samples the mirGFF3 lacks: ['S0']"),
    (lambda files, base: (base / 'set1.fa').write_text('>ERCC-00002\nACGT\n'), "spike-in 'ERCC-00002' is in the sets twice"),
])
def test_spikein_inputs_that_stop_the_build(tmp_path, change, message):
    files = inputs(tmp_path)
    change(files, tmp_path)
    result = build_cli(files, tmp_path / 'unitas.h5mu')
    assert result.returncode != 0 and message in result.stderr, result.stderr


def spikein_counts(mdata, column, value):
    x = _dense(mdata.mod['spikein'].X).copy()
    x[:, column] = value
    mdata.mod['spikein'].X = x


@pytest.mark.parametrize('change, message', [
    (lambda m: m.mod.pop('spikein'), "classes: a spike-in row needs mod['spikein']"),
    (lambda m: spikein_counts(m, 0, 2), "the spike-ins must add up to the spike-in row of mod['classes']"),
    (lambda m: set_var(m, 'classes', 'class', ['spike-in' if c == 'no annotation' else c for c in m.mod['classes'].var['class']]),
     "classes: with mod['spikein'], one spike-in row, without a part"),
    (lambda m: set_var(m, 'spikein', 'set', ['ERCC92', '', 'calibrators.fa', '']), 'every spike-in must have its set and a DNA sequence'),
    (lambda m: set_var(m, 'spikein', 'sequence', ['ACGU', 'TTGG', 'GTCC', '']), 'every spike-in must have its set and a DNA sequence'),
    (lambda m: set_var(m, 'spikein', 'sequence', ['ACGT', 'TTXG', 'GTCC', '']), 'every spike-in must have its set and a DNA sequence'),
    (lambda m: set_var(m, 'spikein', 'sequence', ['ACGT', 'TTGG', 'GTCC', 'A']), 'and __ambiguous neither'),
    (lambda m: m.mod['spikein'].uns.update(counted_by='bowtie'), "uns['counted_by'] must be route or spike-in filter"),
])
def test_each_spikein_rule_fails(fresh, change, message):
    assert message in errors_after(fresh, change)


def test_spikein_sequences_may_hold_iupac_codes(fresh):
    """#681: a set's sequence as published, with ambiguity codes (ERCC92's ERCC-00138 has a Y), is a DNA sequence."""
    assert errors_after(fresh, lambda m: set_var(m, 'spikein', 'sequence', ['ACGTRYSWKMBDHVN', 'TTGG', 'GTCC', ''])) == ''


def test_a_spikein_modality_with_ambiguous_elsewhere_fails(fresh, tmp_path):
    spikein = fresh.mod['spikein']
    fresh.mod['spikein'] = spikein[:, [3, 0, 1, 2]].copy()
    assert 'at least one spike-in, then __ambiguous as the last feature and only there' in ' | '.join(smallrna_mudata.check(fresh))


def test_a_sample_may_be_called_spikein(tmp_path):
    """#647 review: the spike-in table's first column is read by position, so a sample named like its header is a
    sample."""
    (tmp_path / 'set.fa').write_text('>S1 one\nacgu\n>S2\nTTGG\n')
    (tmp_path / 'spikeins.tsv').write_text('spikein\tspikein\tB\nS1\t2\t0\nS2\t1\t4\n__ambiguous\t0\t1\n')
    sets = smallrna_mudata.read_spikein_sets([('mine', str(tmp_path / 'set.fa'))])
    var, x = smallrna_mudata.read_spikeins(str(tmp_path / 'spikeins.tsv'), sets, ['B', 'spikein'])
    assert list(var.index) == ['S1', 'S2', '__ambiguous'] and list(var['sequence']) == ['ACGT', 'TTGG', '']
    assert x.tolist() == [[0, 4, 1], [2, 1, 0]]


def test_a_spikein_modality_needs_a_spikein_and_one_cannot_be_ambiguous(fresh):
    """#647 review: __ambiguous alone is no spike-in table; with one spike-in no read lies on several."""
    spikein = fresh.mod['spikein']
    fresh.mod['spikein'] = spikein[:, [3]].copy()
    assert 'at least one spike-in, then __ambiguous' in ' | '.join(smallrna_mudata.check(fresh))
    fresh.mod['spikein'] = spikein[:, [0, 3]].copy()  # ERCC-00002 and 0.5 ambiguous reads
    assert 'with one spike-in, no read can be on several' in ' | '.join(smallrna_mudata.check(fresh))
    fresh.mod['spikein'] = spikein[:, [0, 3]].copy()
    fresh.mod['spikein'].X = _dense(fresh.mod['spikein'].X) * np.array([1.0, 0.0])
    assert 'no read can be on several' not in ' | '.join(smallrna_mudata.check(fresh))


def loci_of(mdata):
    var = mdata.mod['isomir'].var
    return pd.DataFrame({'read': var['read'].astype(str).to_numpy(), 'mirna': var['mirna'].astype(str).to_numpy(), 'reference': '19',
                         'start': np.arange(len(var), dtype='int64') * 100 + 1, 'end': np.arange(len(var), dtype='int64') * 100 + 22,
                         'strand': pd.Categorical(['+', '-'] * (len(var) // 2) + ['+'] * (len(var) % 2))})


def test_the_isomir_modality_can_hold_where_its_reads_lie(fresh, tmp_path):
    """#628: a route that records its reads' loci keeps them in mod['isomir'].uns['loci'], a row per read, miRNA and
    locus."""
    fresh.mod['isomir'].uns['loci'] = loci_of(fresh)
    assert smallrna_mudata.check(fresh) == []
    fresh.write(tmp_path / 'loci.h5mu')
    back = mudata.read_h5mu(tmp_path / 'loci.h5mu')
    assert smallrna_mudata.check(back) == [] and back.mod['isomir'].uns['loci']['start'].dtype == np.int64
    fresh.mod['isomir'].uns['loci'] = loci_of(fresh).drop(columns='strand')
    assert "uns['loci'] must be a table with the columns" in ' | '.join(smallrna_mudata.check(fresh))
    loci = loci_of(fresh)
    loci.loc[0, 'mirna'] = 'miR-0000'
    fresh.mod['isomir'].uns['loci'] = loci
    assert "uns['loci'] names miRNAs that are not features: ['miR-0000']" in ' | '.join(smallrna_mudata.check(fresh))
    # a feature the read is not counted on: a locus for an isomiR the object does not have (#638 review)
    loci = loci_of(fresh)
    var = fresh.mod['isomir'].var
    loci.loc[0, 'mirna'] = next(n for n in fresh.mod['mirna'].var_names if (loci.loc[0, 'read'], n) not in set(zip(var['read'], var['mirna'])))
    fresh.mod['isomir'].uns['loci'] = loci
    assert "uns['loci'] has reads and miRNAs that are not isomiRs: [('{}', '{}')]".format(loci.loc[0, 'read'], loci.loc[0, 'mirna']) in \
        ' | '.join(smallrna_mudata.check(fresh))
    # a read and miRNA at a second locus (a mature of two hairpins) is a row of its own
    loci = loci_of(fresh)
    fresh.mod['isomir'].uns['loci'] = pd.concat([loci, loci.iloc[[0]].assign(reference='7', start=501, end=522)], ignore_index=True)
    assert smallrna_mudata.check(fresh) == []


def test_build_reads_the_loci_of_a_route_that_records_them(tmp_path):
    """#628: `build --loci` reads the route's table (LOCI_COLUMNS) as format v1 into mod['isomir'].uns['loci'], start and
    end as integers, an empty table too; the object is validated with it."""
    files = inputs(tmp_path, route='biocore')
    loci = loci_of(build_object(files, route='biocore'))
    loci = pd.concat([loci, loci.iloc[[0]].assign(reference='7', start=501, end=522)], ignore_index=True)
    path = tmp_path / 'isomir_loci.tsv'
    loci.to_csv(path, sep='\t', index=False)
    result = build_cli(files, tmp_path / 'biocore.h5mu', route='biocore', loci=path)
    assert result.returncode == 0, result.stderr
    back = mudata.read_h5mu(tmp_path / 'biocore.h5mu').mod['isomir'].uns['loci']
    assert list(back.columns) == list(smallrna_mudata.LOCI_COLUMNS) and back['start'].dtype == np.int64
    assert back.astype(str).values.tolist() == loci.astype(str).values.tolist()
    path.write_text('\t'.join(smallrna_mudata.LOCI_COLUMNS) + '\n')
    result = build_cli(files, tmp_path / 'empty.h5mu', route='biocore', loci=path)
    assert result.returncode == 0, result.stderr
    assert mudata.read_h5mu(tmp_path / 'empty.h5mu').mod['isomir'].uns['loci']['end'].dtype == np.int64
    # format v1's stops, integers, and the contract's rules
    for text, message in (('read\tread\tmirna\treference\tstart\tend\tstrand\n', "columns named twice: ['read']"),
                          ('read\tmirna\treference\tstart\tend\tstrand\nAAA\tmiR-1\t19\t1\t22\n', 'line 2 has 5 fields'),
                          ('read\tmirna\treference\tstart\tend\tstrand\nAAA\tmiR-1\t19\tone\t22\t+\n', 'start and end must be integers'),
                          ('read\tmirna\treference\tstart\tend\tstrand\nAAA\tmiR-0000\t19\t1\t22\t+\n', 'names miRNAs that are not features')):
        path.write_text(text)
        result = build_cli(files, tmp_path / 'broken.h5mu', route='biocore', loci=path)
        assert result.returncode != 0 and message in result.stderr, result.stderr
    # without --loci, no table
    result = build_cli(files, tmp_path / 'none.h5mu', route='biocore')
    assert result.returncode == 0 and 'loci' not in mudata.read_h5mu(tmp_path / 'none.h5mu').mod['isomir'].uns


def broken_loci(column, value, row=0):
    def change(m):
        loci = loci_of(m)
        if column == 'twice':
            loci = pd.concat([loci, loci.iloc[[row]]], ignore_index=True)
        else:
            loci[column] = loci[column] if isinstance(value, int) else loci[column].astype(object)
            loci.loc[row, column] = value
        m.mod['isomir'].uns['loci'] = loci
    return change


@pytest.mark.parametrize('change, message', [
    (broken_loci('read', ''), 'must have a read, miRNA, reference and strand in every row'),
    (broken_loci('reference', ''), 'must have a read, miRNA, reference and strand in every row'),
    (broken_loci('start', 0), 'start and end must be integers, 1 <= start <= end'),
    (broken_loci('end', 0), 'start and end must be integers, 1 <= start <= end'),
    (broken_loci('start', 1.5), 'start and end must be integers'),
    (broken_loci('strand', '.'), 'strand must be + or -'),
    (broken_loci('twice', None), 'has a row twice'),
])
def test_loci_rows_must_be_complete_and_placed(fresh, change, message):
    """#635 review: every locus row has its read, miRNA, reference and strand, 1-based inclusive coordinates, once."""
    assert message in errors_after(fresh, change)


def test_the_build_stops_on_v1_tables_that_do_not_fit(tmp_path):
    files = inputs(tmp_path)
    text = files['totals'].read_text()
    (tmp_path / 'other.tsv').write_text(text.replace('S2\tspike-in\t', 'S2\tspike-ins\t'))
    result = build_cli(dict(files, totals=tmp_path / 'other.tsv'), tmp_path / 'x.h5mu')
    assert result.returncode != 0 and 'sample S2 has other class rows than sample S1' in result.stderr and not (tmp_path / 'x.h5mu').exists()
    # a column named twice, a short row and a long row stop the read (#635 review): pandas would rename or pad them
    trf_text = files['trf'].read_text()
    for name, bad, message in (('twice.tsv', trf_text.replace('\tabsolute\n', '\tabsolute\tabsolute\n', 1), "columns named twice: ['absolute']"),
                                ('short.tsv', trf_text.replace('\t12\n', '\n', 1), 'line 2 has 4 fields, the header has 5'),
                                ('long.tsv', trf_text.replace('\t12\n', '\t12\t13\n', 1), 'line 2 has 6 fields, the header has 5')):
        (tmp_path / name).write_text(bad)
        result = build_cli(dict(files, trf=tmp_path / name), tmp_path / 'x.h5mu')
        assert result.returncode != 0 and message in result.stderr and not (tmp_path / 'x.h5mu').exists(), result.stderr
    (tmp_path / 'bad_counts.tsv').write_text(files['ncrna_counts'].read_text() + 'S1\ttRNA|tRNA-Ala-AGC-1-1\t1\n')
    result = build_cli(dict(files, ncrna_counts=tmp_path / 'bad_counts.tsv'), tmp_path / 'x.h5mu')
    assert result.returncode != 0 and "['tRNA|tRNA-Ala-AGC-1-1'] not in" in result.stderr
    (tmp_path / 'bad_trf.tsv').write_text(files['trf'].read_text().replace('\t12\n', '\tx\n', 1))
    result = build_cli(dict(files, trf=tmp_path / 'bad_trf.tsv'), tmp_path / 'x.h5mu')
    assert result.returncode != 0 and 'absolute must be non-negative numbers' in result.stderr
    # the miRNA class must be the mirGFF3's miRNA reads: the build validates before it writes
    (tmp_path / 'mir.tsv').write_text(text.replace('S1\tmiRNA\t\t', 'S1\tmiRNA\t\t1', 1))
    result = build_cli(dict(files, totals=tmp_path / 'mir.tsv'), tmp_path / 'x.h5mu')
    assert result.returncode != 0 and "the miRNA class must equal the sum of mod['isomir'].X" in result.stderr and not (tmp_path / 'x.h5mu').exists()


def unitas_totals_agree(base, mdata):
    """The isomiR counts of each sample add up to UNITAS's own miRNA table (mir_counts.tsv) there: the assignment moves
    reads between miRNAs, never in or out."""
    delivered = pd.read_csv(base / 'mir_counts.tsv', sep='\t', index_col=0)
    np.testing.assert_allclose(_dense(mdata.mod['isomir'].X).sum(axis=1), delivered[list(mdata.obs_names)].to_numpy(dtype=float).sum(axis=0), rtol=1e-12)


def test_the_object_has_the_sequences_of_its_hairpins(built, tmp_path):
    """#556: mod['mirna'].uns['hairpins'], a row per hairpin the features name, with the sequence the reads were placed on
    (so a placed read's templated part is that sequence at its span) and the release's hairpins; text through the file,
    an empty value an empty string."""
    base, mdata = built
    table = mdata.mod['mirna'].uns['hairpins']
    assert list(table.columns) == list(mirgff3.HAIRPIN_COLUMNS) + ['mirbase_confidence'] and dict(zip(table['hairpin'], table['sequence'])) == HAIRPINS
    assert list(table['mirbase_confidence']) == [''] * len(table)  # built without a confidence source (#694)
    assert table.set_index('hairpin').loc['miR-9002', 'mirbase_hairpins'] == 'mmu-mir-9002-1,mmu-mir-9002-2'
    sequence = dict(zip(table['hairpin'], table['sequence']))
    var = mdata.mod['isomir'].var
    plain = var[(var['placement'] == 'placed') & (var['iso_add3p'] == 0) & (var['iso_snv'] == 0)]
    assert len(plain) and all(sequence[h][s - 1:e] == r for h, s, e, r in zip(plain['hairpin'], plain['start'], plain['end'], plain['read']))
    # a MirGeneDB reference gives no miRBase hairpins: empty strings, also after the file
    fresh = mudata.read_h5mu(base / 'unitas.h5mu')
    assert 'a MirGeneDB reference records no miRBase hairpins' in ' | '.join(
        smallrna_mudata.hairpin_errors(fresh.mod['mirna'], fresh.mod['isomir'], 'mirgenedb'))
    fresh.mod['mirna'].uns['hairpins'] = table.assign(mirbase_hairpins='', hairpin_accessions='')
    for column in ('mirbase_hairpins', 'hairpin_accessions'):
        set_var(fresh, 'mirna', column, '')
    fresh.write(tmp_path / 'mirgenedb.h5mu')
    back = mudata.read_h5mu(tmp_path / 'mirgenedb.h5mu')
    assert list(back.mod['mirna'].uns['hairpins']['hairpin_accessions']) == [''] * len(table)
    assert smallrna_mudata.hairpin_errors(back.mod['mirna'], back.mod['isomir'], 'mirgenedb') == []


def change_hairpins(mdata, change):
    table = mdata.mod['mirna'].uns['hairpins'].copy()
    mdata.mod['mirna'].uns['hairpins'] = change(table)
    return ' | '.join(smallrna_mudata.check(mdata))


# Synthetic miRBase confidence classes of the fixture's release hairpins (#694). The route's miR-9002 stands for two
# miRBase hairpins of one sequence with different classes, as two rat hairpins in miRBase 23.1 have.
CONFIDENCE = {'MI9000001': 'High', 'MI9000002': 'Not enough data', 'MI9000003': 'Medium', 'MI9000004': 'Low', 'MI9000005': 'High',
              'MI9000006': 'High', 'MI9000007': 'Not enough data', 'MI9000008': 'Medium'}
CONFIDENCE_SOURCE = 'miRBase 22 browse table, retrieved 2026-12-10'
# the fixture's miRBase hairpins, as its hairpin table pairs them
HAIRPIN_NAMES = {'MI9000001': 'mmu-let-7z-1', 'MI9000002': 'mmu-let-7z-2', 'MI9000003': 'mmu-mir-9001', 'MI9000004': 'mmu-mir-9002-1',
                 'MI9000005': 'mmu-mir-9002-2', 'MI9000006': 'mmu-mir-9003a', 'MI9000007': 'mmu-mir-9003b', 'MI9000008': 'mmu-mir-9004c'}


def write_confidence(path, classes=CONFIDENCE, release='22', retrieved='2026-12-10', extra=(), names=HAIRPIN_NAMES):
    """gcfdb's confidence table (gcfdb/scripts/mirbase_confidence.py) for the fixture's release."""
    with open(path, 'w') as fh:
        fh.write('accession\tname\tconfidence\trelease\tretrieved\n')
        fh.writelines('{}\t{}\t{}\t{}\t{}\n'.format(a, names.get(a, 'mmu-mir-y{}'.format(i)), c, release, retrieved)
                      for i, (a, c) in enumerate(list(classes.items()) + list(extra)))
    return path


@pytest.fixture(scope='module')
def with_confidence(tmp_path_factory):
    """The fixture's object built with and without the confidence table, from the same inputs."""
    base = tmp_path_factory.mktemp('confidence')
    files = inputs(base)
    for name, extra in (('without', {}), ('with', {'hairpin-confidence': write_confidence(base / 'confidence.tsv')})):
        result = build_cli(files, base / '{}.h5mu'.format(name), **extra)
        assert result.returncode == 0, result.stderr
    return base, mudata.read_h5mu(base / 'without.h5mu'), mudata.read_h5mu(base / 'with.h5mu')


def test_each_mirbase_hairpin_has_its_confidence_class(with_confidence):
    """#694: uns['hairpins']['mirbase_confidence'] gives each MI accession of a row its class, in their order, never one
    class for a route hairpin that stands for several; uns['reference'] names the source."""
    _, _, mdata = with_confidence
    table = mdata.mod['mirna'].uns['hairpins'].set_index('hairpin')
    assert table.loc['miR-9002', 'hairpin_accessions'] == 'MI9000004,MI9000005' and table.loc['miR-9002', 'mirbase_confidence'] == 'Low,High'
    for accessions, classes in zip(table['hairpin_accessions'], table['mirbase_confidence']):
        assert classes.split(',') == [CONFIDENCE[a] for a in accessions.split(',')]
    assert 'Not enough data' in set(','.join(table['mirbase_confidence']).split(','))
    assert mdata.uns['reference']['mirbase_confidence'] == CONFIDENCE_SOURCE
    assert smallrna_mudata.check(mdata) == []


def test_the_confidence_classes_change_nothing_else(with_confidence, tmp_path):
    """#694: built with the classes, the object is the one built without them but for the column, the reference record
    and nothing else; its exported tables are byte for byte the same."""
    base, without, with_ = with_confidence
    assert list(without.mod) == list(with_.mod) and without.obs.equals(with_.obs)
    for name in without.mod:
        a, b = without.mod[name], with_.mod[name]
        assert a.obs.equals(b.obs) and a.var.equals(b.var), name
        assert np.array_equal(_dense(a.X), _dense(b.X)), name
        assert set(a.layers.keys()) == set(b.layers.keys()) and all(np.array_equal(_dense(a.layers[k]), _dense(b.layers[k])) for k in a.layers.keys() if k is not None), name
        assert set(a.uns) == set(b.uns), name
        for key in a.uns:
            if name == 'mirna' and key == 'hairpins':
                assert a.uns[key].drop(columns='mirbase_confidence').equals(b.uns[key].drop(columns='mirbase_confidence'))
            elif isinstance(a.uns[key], pd.DataFrame):
                assert a.uns[key].equals(b.uns[key]), (name, key)
            else:
                assert a.uns[key] == b.uns[key], (name, key)
    assert set(without.uns) == set(with_.uns)
    for key in without.uns:
        expected = dict(without.uns[key], mirbase_confidence=CONFIDENCE_SOURCE) if key == 'reference' else without.uns[key]
        assert json.dumps(expected, sort_keys=True, default=str) == json.dumps(with_.uns[key], sort_keys=True, default=str), key
    # every table a UNITAS object gives (isomir_loci is biocore's)
    tables = ('mir_counts', 'mir_features', 'isomir_counts', 'isomir_anno') + tuple(t for t in smallrna_mudata.EXPORT_OPTIONAL if t != 'isomir_loci')
    for name in ('without', 'with'):
        cmd = [sys.executable, str(SCRIPTS / 'smallrna_mudata.py'), 'export', str(base / '{}.h5mu'.format(name))]
        for table in tables:
            cmd += ['--' + table.replace('_', '-'), str(tmp_path / name / '{}.tsv'.format(table))]
        (tmp_path / name).mkdir()
        result = subprocess.run(cmd, capture_output=True, text=True)
        assert result.returncode == 0, result.stderr
    written = sorted(p.name for p in (tmp_path / 'without').iterdir())
    assert written == sorted(p.name for p in (tmp_path / 'with').iterdir()) and len(written) >= 10
    for table in written:
        assert (tmp_path / 'without' / table).read_bytes() == (tmp_path / 'with' / table).read_bytes(), table


def test_a_confidence_source_that_does_not_fit_stops_the_build(tmp_path):
    files = inputs(tmp_path)
    missing = dict(CONFIDENCE)
    del missing['MI9000005']
    cases = {
        'a miRBase hairpin without a class': (dict(classes=missing), "1 miRBase hairpins without a confidence class in the source: ['MI9000005']"),
        'another release': (dict(release='23.1'), 'the classes of miRBase 23.1, but the reference is miRBase 22'),
        'an accession twice': (dict(extra=[('MI9000001', 'Low')]), "accessions twice: ['MI9000001']"),
        "the browse page's '-'": (dict(extra=[('MI9000099', '-')]), "classes other than High, Medium, Low, Not enough data: ['-']"),
        'two names swapped': (dict(names=dict(HAIRPIN_NAMES, MI9000004='mmu-mir-9002-2', MI9000005='mmu-mir-9002-1')),
                              "miRBase hairpins whose name in the source differs (accession, name, name in the source): "
                              "[('MI9000004', 'mmu-mir-9002-1', 'mmu-mir-9002-2'), ('MI9000005', 'mmu-mir-9002-2', 'mmu-mir-9002-1')]"),
    }
    for case, (arguments, message) in cases.items():
        path = write_confidence(tmp_path / 'confidence.tsv', **arguments)
        result = build_cli(files, tmp_path / 'out.h5mu', **{'hairpin-confidence': path})
        assert result.returncode != 0 and message in result.stderr, (case, result.stderr)
        assert not (tmp_path / 'out.h5mu').exists()
    write_confidence(tmp_path / 'confidence.tsv')
    with open(tmp_path / 'confidence.tsv', 'a') as fh:  # a second retrieval date
        fh.write('MI9000099\tmmu-mir-y\tHigh\t22\t2026-12-11\n')
    result = build_cli(files, tmp_path / 'out.h5mu', **{'hairpin-confidence': tmp_path / 'confidence.tsv'})
    assert result.returncode != 0 and "one retrieved on every row, got ['2026-12-10', '2026-12-11']" in result.stderr, result.stderr


def test_a_mirgenedb_reference_takes_no_confidence_source(tmp_path):
    files = inputs(tmp_path)
    reference = (tmp_path / 'reference.tsv').read_text().replace('mirna_database\tmirbase', 'mirna_database\tmirgenedb')
    assert 'mirgenedb' in reference
    (tmp_path / 'mirgenedb_reference.tsv').write_text(reference)
    with pytest.raises(SystemExit) as stop:
        smallrna_mudata.build(*(str(files[k]) if k != 'reference' else str(tmp_path / 'mirgenedb_reference.tsv') for k in BUILD_ARGS), 'unitas',
                              hairpins=str(files['hairpin_table']), hairpin_confidence=str(write_confidence(tmp_path / 'confidence.tsv')))
    assert 'miRBase confidence classes (--hairpin-confidence) come with a miRBase reference; the reference is mirgenedb' in str(stop.value)


def test_the_validator_keeps_the_three_confidence_states_apart(with_confidence):
    """A class for each MI accession with a named source; an empty column without one; anything between fails."""
    base, without, with_ = with_confidence
    without = mudata.read_h5mu(base / 'without.h5mu')  # changed below; the module's objects stay as built
    filled = with_.mod['mirna'].uns['hairpins']['mirbase_confidence']
    message = "but uns['reference'] records no mirbase_confidence source"
    assert message in change_hairpins(without, lambda t: t.assign(mirbase_confidence=list(filled)))
    rule = "must give a class of High, Medium, Low, Not enough data for each MI accession"
    for change in (lambda t: t.assign(mirbase_confidence=''),  # a source, but no classes
                   lambda t: t.assign(mirbase_confidence=[c.split(',')[0] for c in t['mirbase_confidence']]),  # one class for two
                   lambda t: t.assign(mirbase_confidence=[c.replace('Not enough data', '-') for c in t['mirbase_confidence']])):
        assert rule in change_hairpins(mudata.read_h5mu(base / 'with.h5mu'), change)
    mdata = mudata.read_h5mu(base / 'with.h5mu')
    for source in (' ', 'miRBase 23.1 browse table, retrieved 2026-12-10', 'miRBase 22 browse table'):  # blank, another release, no date
        mdata.uns['reference'] = dict(mdata.uns['reference'], mirbase_confidence=source)
        assert "uns['reference']['mirbase_confidence'] must name the source of the confidence classes of the reference's release" in \
            ' | '.join(smallrna_mudata.check(mdata)), source
    without.mod['mirna'].uns['hairpins'] = without.mod['mirna'].uns['hairpins'].drop(columns='mirbase_confidence')
    assert 'must be a table with the columns hairpin, sequence, mirbase_hairpins, hairpin_accessions, mirbase_confidence' in ' | '.join(smallrna_mudata.check(without))


@pytest.mark.parametrize('change, message', [
    (lambda t: t.drop(columns='sequence'), "uns['hairpins'] must be a table with the columns"),
    (lambda t: t.assign(hairpin_accessions=[None] + list(t['hairpin_accessions'][1:])), "uns['hairpins'] must be text in every cell"),
    (lambda t: t.iloc[1:], "a row for each hairpin of var['hairpins'] and no other; missing ['let-7z-1']"),
    (lambda t: pd.concat([t, t.iloc[[0]].assign(hairpin='miR-0000')], ignore_index=True), "extra ['miR-0000']"),
    (lambda t: pd.concat([t, t.iloc[[0]]], ignore_index=True), "uns['hairpins'] must name each hairpin once"),
    (lambda t: t.assign(sequence=t['sequence'].str.replace('T', 'U')), "uns['hairpins'] sequences must be DNA"),
    (lambda t: t.assign(sequence=['A' * 80] + list(t['sequence'][1:])), "matures whose sequence is not in each of their hairpins"),
    (lambda t: t.assign(hairpin_accessions=['MI9000001,MI9000002,MI1'] + list(t['hairpin_accessions'][1:])), 'one MI accession per miRBase hairpin'),
    (lambda t: t.assign(hairpin_accessions=t['hairpin_accessions'].str.replace('MI', 'mi')), 'one MI accession per miRBase hairpin'),
    (lambda t: t.assign(mirbase_hairpins=[''] + list(t['mirbase_hairpins'][1:]), hairpin_accessions=[''] + list(t['hairpin_accessions'][1:])),
     "from a miRBase reference, every row of uns['hairpins'] names its miRBase hairpins"),
    (lambda t: t.assign(hairpin_accessions=[t['hairpin_accessions'][1], t['hairpin_accessions'][0]] + list(t['hairpin_accessions'][2:])),
     "features whose var['mirbase_hairpins'] and var['hairpin_accessions'] are not those of their hairpins' rows"),
])
def test_each_hairpin_rule_fails(fresh, change, message):
    assert message in change_hairpins(fresh, change)


def test_a_hairpin_base_under_a_placed_read_but_outside_the_matures_must_be_the_reads(fresh):
    """#640 review: a flanking base that a placed read covers, changed in the table, leaves every mature in its hairpin
    but no longer matches the read."""
    sequence = dict(zip(*(fresh.mod['mirna'].uns['hairpins'][c] for c in ('hairpin', 'sequence'))))
    mirna = fresh.mod['mirna'].var[lambda v: v['kind'] == 'mature']
    covered = collections.defaultdict(set)
    for mature, on in zip(mirna['sequence'].astype(str), mirna['hairpins'].astype(str)):
        for h in on.split(','):
            start = sequence[h].find(mature)
            covered[h].update(range(start, start + len(mature)))
    placed = fresh.mod['isomir'].var[lambda v: v['placement'] == 'placed']
    hairpin, k = next((h, k) for h, s, r, a in zip(placed['hairpin'], placed['start'], placed['read'], placed['iso_add3p'])
                      for k in range(int(s) - 1, int(s) - 1 + len(r) - int(a)) if k not in covered[h])
    changed = sequence[hairpin][:k] + OTHER[sequence[hairpin][k]] + sequence[hairpin][k + 1:]
    message = change_hairpins(fresh, lambda t: t.assign(sequence=[changed if h == hairpin else q for h, q in zip(t['hairpin'], t['sequence'])]))
    assert "placed reads whose templated part is not their hairpin's sequence in mirna.uns['hairpins'] at their span" in message
    assert 'matures whose sequence is not in each' not in message


def change_span(mdata, placement, change):
    """`change`(start, end, read length, hairpin length) -> (start, end) for the first row of `placement`; the errors."""
    var = mdata.mod['isomir'].var.copy()
    sequence = dict(zip(mdata.mod['mirna'].uns['hairpins']['hairpin'], mdata.mod['mirna'].uns['hairpins']['sequence']))
    name = var.index[var['placement'] == placement][0]
    row = var.loc[name]
    var.loc[name, ['start', 'end']] = change(int(row['start']), int(row['end']), len(row['read']), len(sequence[row['hairpin']]))
    mdata.mod['isomir'].var = var
    return ' | '.join(smallrna_mudata.check(mdata))


@pytest.mark.parametrize('placement, change, message', [
    ('no_mature', lambda s, e, n, h: (h - n + 2, h + 1), 'not within their hairpin'),
    ('no_mature', lambda s, e, n, h: (0, n - 1), 'not within their hairpin'),
    ('no_mature', lambda s, e, n, h: (s, e + 1), 'span more than the read'),
    ('placed', lambda s, e, n, h: (s, e - 1), 'placed rows whose start and end do not span the whole read'),
    ('no_mature', lambda s, e, n, h: (s + 1, e), 'reaches neither end of their hairpin'),  # the fixture's arm read is inside its hairpin
])
def test_each_span_rule_fails(fresh, placement, change, message):
    """#700: a row's start and end lie within its hairpin and span its read; a read without placement spans less only
    where it runs past the hairpin, clipped to its bases on it."""
    assert message in change_span(fresh, placement, change)


@pytest.mark.parametrize('placement, column', [('no_mature', 'end'), ('placed', 'start')])
def test_a_nonnumeric_coordinate_is_reported_before_the_span_checks(fresh, placement, column):
    """#714 review: a text coordinate on one row is a type error, not a reason to skip the span checks silently or to
    stop the validator with an exception (the placed rows' template check casts start too)."""
    var = fresh.mod['isomir'].var.copy()
    var[column] = var[column].astype(object)
    var.loc[var.index[var['placement'] == placement][0], column] = 'x'
    fresh.mod['isomir'].var = var
    assert 'isomir: start and end must be signed integers' in smallrna_mudata.check(fresh)


def test_a_clipped_row_reaches_a_hairpin_end_and_a_bad_tail_count_on_an_unplaced_row_is_left_to_the_variant_checks():
    """The clipped bases may mismatch the hairpin (the route clips by the read's genome locus); the span must reach an
    end. A placed read's added bases may run past the last base."""
    sequence = {'hp': 'ACGT' * 15}
    var = pd.DataFrame({'read': ['TTTTACGTACGTACCT', 'ACGTACGTACGTTTTT', 'ACGTACGTACGTTTTT', 'A' * 64, 'ACGTAA', 'ACGTACGTACGTTTTT'],
                        'hairpin': 'hp', 'placement': ['beyond_limits'] * 4 + ['placed', 'no_mature'],
                        'start': [1, 49, 45, 1, 57, 2], 'end': [12, 60, 56, 60, 62, 13], 'iso_add3p': [0, 0, 0, 0, 2, 'x']},
                       index=['before', 'after', 'inside', 'spans', 'tail', 'bad'])
    assert smallrna_mudata.span_errors(var, sequence) == [
        "isomir: rows clipped to part of the read whose span reaches neither end of their hairpin: ['inside', 'bad']"]


def test_a_substitution_must_be_the_hairpin_base_at_its_position(fresh):
    var = fresh.mod['isomir'].var
    name = var.index[(var['placement'] == 'placed').to_numpy() & (var['iso_snv'].fillna(0).astype('int64') > 0).to_numpy()][0]
    ref = var['iso_snv_ref'].copy()
    ref[name] = OTHER[ref[name]]
    set_var(fresh, 'isomir', 'iso_snv_ref', ref)
    assert "placed reads whose templated part is not their hairpin's sequence" in ' | '.join(smallrna_mudata.check(fresh))


def test_the_object_has_the_genome_loci_of_its_matures(built):
    """#556: mod['mirna'].uns['mirna_loci'], mirna_loci.py's table with its positions as integers and empty values as
    empty strings through the file, and the genome and gene annotation it is on in uns['reference']."""
    base, mdata = built
    table = mdata.mod['mirna'].uns['mirna_loci']
    assert list(table.columns) == list(mirgff3.MIRNA_LOCI_COLUMNS)
    assert all(table[c].dtype == np.int64 for c in mirgff3.MIRNA_LOCI_INTEGERS)
    written = pd.read_csv(base / 'mirna_loci.tsv', sep='\t', dtype=str, keep_default_na=False)
    assert table.astype(str).values.tolist() == written.values.tolist() and '' in set(table['host_genes'])
    assert {k: mdata.uns['reference'][k] for k in ('genome_assembly', 'gene_annotation')} == {
        'genome_assembly': GENOME_ASSEMBLY, 'gene_annotation': GENE_ANNOTATION}
    let7 = table[(table['mirna'] == 'let-7z-5p') & (table['hairpin_accession'] == 'MI9000001')].iloc[0]
    sequence = dict(zip(mdata.mod['mirna'].uns['hairpins']['hairpin'], mdata.mod['mirna'].uns['hairpins']['sequence']))
    assert sequence['let-7z-1'][let7['start'] - let7['hairpin_start']:][:len(LET7)] == LET7


def change_loci(mdata, change, reference=None):
    mdata.mod['mirna'].uns['mirna_loci'] = change(mdata.mod['mirna'].uns['mirna_loci'].copy())
    if reference:
        mdata.uns['reference'] = dict(mdata.uns['reference'], **reference)
    return ' | '.join(smallrna_mudata.check(mdata))


def first(column, value):
    return lambda t: t.assign(**{column: [value] + list(t[column][1:])})


@pytest.mark.parametrize('change, message', [
    (lambda t: t.drop(columns='hairpin_end'), "uns['mirna_loci'] must be a table with the columns"),
    (lambda t: t.astype({'start': str}), "must have start, end, hairpin_start, hairpin_end as int64 and text in the other columns"),
    (lambda t: pd.concat([t, t.iloc[[0]]], ignore_index=True), 'must list each mature, miRBase hairpin and locus once'),
    (first('mirna', 'miR-0000'), "names miRNAs that are not mature features: ['miR-0000']"),
    (first('hairpin', 'miR-9001'), "rows whose hairpin or miRBase hairpin is not the feature's"),
    (first('hairpin_accession', 'MI9000003'), "rows whose hairpin or miRBase hairpin is not the feature's"),
    (lambda t: t.assign(start=t['start'] + 1, end=t['end'] + 1), "whose spans do not hold the mature's and hairpin's sequences"),
    (lambda t: t.assign(hairpin_end=t['hairpin_end'] + 1), "whose spans do not hold"),
    (lambda t: t.assign(end=t['end'] - 1), "whose spans do not hold"),
    (first('strand', '.'), "rows without a chromosome, strand and span_from"),
    (first('span_from', 'guess'), "rows without a chromosome, strand and span_from"),
    (first('chromosome', ''), "rows without a chromosome, strand and span_from"),  # #642 review
    (first('chromosome', '  '), "rows without a chromosome, strand and span_from"),
    (lambda t: t.assign(host_gene_names=t['host_gene_names'].where(t['host_genes'] == '', 'one,two,three')), 'as many host gene names as host genes'),
    (lambda t: t.assign(mirna_genes=t['mirna_genes'].where(t['mirna_genes'] == '', ',')), 'without empty items'),
    # #642 review: two host genes, one name and an empty one
    (lambda t: t.assign(host_genes=['G1,G2'] + list(t['host_genes'][1:]), host_gene_names=['N1,'] + list(t['host_gene_names'][1:])),
     'without empty items'),
    (lambda t: t.assign(host_genes=['G1,G2'] + list(t['host_genes'][1:]), host_gene_names=['N1, '] + list(t['host_gene_names'][1:])),
     'without empty items'),
])
def test_each_mirna_loci_rule_fails(fresh, change, message):
    assert message in change_loci(fresh, change)


def test_the_loci_go_with_a_mirbase_reference_and_its_genome(fresh):
    assert 'must record the genome_assembly and gene_annotation' in change_loci(fresh, lambda t: t, {'genome_assembly': ''})
    for key in ('genome_assembly', 'gene_annotation'):  # #642 review
        assert 'must record the genome_assembly and gene_annotation' in change_loci(fresh, lambda t: t, {key: '  '})
    assert "uns['mirna_loci'] comes with a miRBase reference only" in change_loci(fresh, lambda t: t, {'mirna_database': 'mirgenedb'})
    fresh.uns['reference'] = dict(fresh.uns['reference'], mirna_database='mirbase')
    fresh.mod['mirna'].uns.pop('mirna_loci')
    assert "an object from miRBase needs uns['mirna_loci']" in ' | '.join(smallrna_mudata.check(fresh))


def test_the_matures_carry_their_reference_geometry(built):
    """#704: mod['mirna'].var's hairpin_offsets and hairpin_after give each mature's first copy in each hairpin of
    var['hairpins'], in that order; identity is that of its hairpins (two loci, or a mature on two hairpins);
    shares_with is empty where no other hairpin holds a core; an arm feature has none of them; text through the file."""
    base, mdata = built
    mirna = mdata.mod['mirna']
    sequence = dict(zip(mirna.uns['hairpins']['hairpin'], mirna.uns['hairpins']['sequence']))
    var = mirna.var
    for name, row in var[var['kind'] == 'mature'].iterrows():
        on, mature = row['hairpins'].split(','), row['sequence']
        assert row['hairpin_offsets'] == ','.join(str(sequence[h].find(mature)) for h in on), name
        assert row['hairpin_after'] == ','.join(str(len(sequence[h]) - sequence[h].find(mature) - len(mature)) for h in on), name
    assert var.loc['miR-9003a-3p', ['hairpins', 'hairpin_offsets', 'hairpin_after']].tolist() == ['miR-9003a,miR-9003b', '56,54', '12,14']
    assert var['identity'].to_dict() == {
        'let-7z-5p': 'shares a mature core', 'miR-9001-5p': 'identifiable', 'miR-9002-5p': 'several loci', 'miR-9002-3p': 'several loci',
        'miR-9003a-3p': 'shares a mature core', 'miR-9003b-3p': 'shares a mature core', 'miR-9004-5p': 'several loci',
        'let-7z-1-3p': '', 'let-7z-2-3p': '', 'miR-9001-3p': '', 'miR-9003a-5p': '', 'miR-9003b-5p': ''}
    assert (var.loc[var['kind'] == 'arm', list(smallrna_mudata.GEOMETRY_COLUMNS)] == '').all().all() and (var['shares_with'] == '').all()
    back = mudata.read_h5mu(base / 'unitas.h5mu').mod['mirna'].var
    columns = list(smallrna_mudata.GEOMETRY_COLUMNS)
    assert back[columns].astype(str).equals(var[columns].astype(str))


def change_mirna_var(mdata, feature, **values):
    var = mdata.mod['mirna'].var.copy()
    for column, value in values.items():
        var[column] = var[column].astype(object)
        var.at[feature, column] = value
    mdata.mod['mirna'].var = var
    return ' | '.join(smallrna_mudata.check(mdata))


GEOMETRY_ANCHORS = "var['hairpin_offsets'] and var['hairpin_after'] must give each mature's first copy"
GEOMETRY_SHARES = "var['shares_with'] must name other hairpins of uns['hairpins'] than the mature's own"
GEOMETRY_IDENTITY = "var['identity'] must be identifiable or the reasons its hairpins are not"


@pytest.mark.parametrize('feature, values, message', [
    ('miR-9001-5p', {'hairpin_offsets': '13'}, GEOMETRY_ANCHORS),
    ('miR-9001-5p', {'hairpin_after': '55'}, GEOMETRY_ANCHORS),
    ('let-7z-5p', {'hairpin_offsets': '12'}, GEOMETRY_ANCHORS),  # one hairpin of two
    ('let-7z-5p', {'hairpin_offsets': '14,12', 'hairpin_after': '56,56'}, GEOMETRY_ANCHORS),  # not in var['hairpins'] order
    ('miR-9001-5p', {'hairpins': ',miR-9001', 'hairpin_offsets': ',12', 'hairpin_after': ',56'}, GEOMETRY_ANCHORS),  # #706 review: an empty name
    ('miR-9001-5p', {'hairpin_after': 56}, "var's hairpin_offsets, hairpin_after, identity, shares_with must be text"),
    ('miR-9001-3p', {'hairpin_offsets': '12'}, "arm features with reference geometry in var"),
    ('miR-9001-5p', {'shares_with': 'miR-9001'}, GEOMETRY_SHARES),
    ('miR-9001-5p', {'shares_with': 'miR-0000'}, GEOMETRY_SHARES),
    ('miR-9001-5p', {'shares_with': 'miR-9004,miR-9004'}, GEOMETRY_SHARES),
    ('miR-9003a-3p', {'shares_with': 'miR-9004'}, GEOMETRY_SHARES),  # miR-9003b-3p, the same sequence, does not
    ('miR-9001-5p', {'identity': 'several loci'}, GEOMETRY_IDENTITY),
    ('miR-9001-5p', {'identity': ''}, GEOMETRY_IDENTITY),
    ('miR-9001-5p', {'shares_with': 'miR-9004'}, GEOMETRY_IDENTITY),  # then both hairpins share a core
    ('miR-9002-5p', {'identity': 'several loci; no locus'}, GEOMETRY_IDENTITY),
])
def test_each_geometry_rule_fails(fresh, feature, values, message):
    assert message in change_mirna_var(fresh, feature, **values)


def test_an_object_without_the_geometry_or_loci_gives_it_so(fresh):
    """An object without the columns (contract version 1) breaks the contract; one without uns['mirna_loci'] has no
    identity but its anchors and shares_with."""
    var = fresh.mod['mirna'].var
    fresh.mod['mirna'].var = var.drop(columns='identity')
    assert "mirna: var lacks ['identity']" in ' | '.join(smallrna_mudata.check(fresh))
    fresh.mod['mirna'].var = var
    loci = fresh.mod['mirna'].uns.pop('mirna_loci')
    geometry = smallrna_mudata.reference_geometry(var, fresh.mod['mirna'].uns['hairpins'], None, 3)
    assert (geometry['identity'] == '').all() and geometry.drop(columns='identity').equals(var[list(geometry.columns)].drop(columns='identity'))
    fresh.mod['mirna'].uns['mirna_loci'] = loci
    with pytest.raises(ValueError, match="matures whose sequence is not in each of their hairpins: \\['miR-9001-5p'\\]"):
        table = fresh.mod['mirna'].uns['hairpins']
        smallrna_mudata.reference_geometry(var, table.assign(sequence=table['sequence'].where(table['hairpin'] != 'miR-9001', 'A' * 80)), loci, 3)


def test_the_build_takes_the_loci_with_their_genome_for_a_mirbase_reference(tmp_path):
    files = inputs(tmp_path)
    result = build_cli(dict(files, genome_assembly=None, gene_annotation=None), tmp_path / 'x.h5mu')
    assert result.returncode != 0 and 'need the genome assembly and gene annotation they are on' in result.stderr
    result = build_cli(dict(files, mirna_loci=None, genome_assembly=None, gene_annotation=None), tmp_path / 'x.h5mu')
    assert result.returncode != 0 and 'come with a miRBase reference, and only with one; the reference is mirbase' in result.stderr
    (tmp_path / 'bad.tsv').write_text(files['mirna_loci'].read_text().replace('\t10012\t', '\tten\t'))
    result = build_cli(dict(files, mirna_loci=tmp_path / 'bad.tsv'), tmp_path / 'x.h5mu')
    assert result.returncode != 0 and 'start, end, hairpin_start, hairpin_end must be integers' in result.stderr
    assert not (tmp_path / 'x.h5mu').exists()


def test_an_isomir_on_a_hairpin_without_a_row_fails(fresh):
    set_var(fresh, 'isomir', 'hairpin', ['miR-0000'] + list(fresh.mod['isomir'].var['hairpin'][1:]))
    assert "var['hairpin'] names hairpins without a row in mirna.uns['hairpins']: ['miR-0000']" in ' | '.join(smallrna_mudata.check(fresh))
    fresh.mod['mirna'].uns.pop('hairpins')
    assert "uns['hairpins'] must be a table" in ' | '.join(smallrna_mudata.check(fresh))


def test_the_isomir_counts_add_up_to_unitas_own_table(built):
    base, mdata = built
    unitas_totals_agree(base, mdata)


def test_no_modality_has_a_sparse_obsm(built):
    """#549 readers: Bioconductor's MuData cannot read a sparse obsm, so the object has none."""
    _, mdata = built
    assert smallrna_mudata.check(mdata) == []
    mdata.mod['isomir'].obsm['extra'] = sp.csr_matrix(np.ones((mdata.n_obs, 2)))
    assert any('sparse obsm' in e for e in smallrna_mudata.check(mdata))


def test_a_read_unitas_lists_under_two_names_is_one_isomir_and_the_route_tables_still_come_back(tmp_path):
    """UNITAS can list one read under two names that resolve to the same mature (here let-7z-1-5p and let-7z-2-5p, both
    let-7z-5p): the object has one isomiR row for it, and the totals still agree with UNITAS's table."""
    files = inputs(tmp_path, extra=[('let-7z-2-5p ', LET7[1:], {"+N0-3'": 0.5})])
    mdata = build_object(files)
    assert smallrna_mudata.check(mdata) == []
    var = mdata.mod['isomir'].var
    both = var[var['read'] == LET7[1:]]
    assert len(both) == 1 and both['hits'].iloc[0] == 1
    np.testing.assert_allclose(_dense(mdata.mod['isomir'][:, both.index].X).ravel(), [4.5, 8.5])
    unitas_totals_agree(tmp_path, mdata)


def switched(tmp_path):
    files = inputs(tmp_path, extra=EVIDENCE_9001, per_sample=switch_rows, labels={SWITCH_READ: SWITCH_LABELS})
    mdata = build_object(files)
    return tmp_path, mdata


def test_a_read_unitas_names_differently_per_sample_has_one_share_per_feature(tmp_path):
    """#554: the read UNITAS's tables list under miR-9001-5p in S1 and miR-9002-5p in S2 is split evenly in both samples;
    the totals still agree with UNITAS's table."""
    base, mdata = switched(tmp_path)
    assert smallrna_mudata.check(mdata) == []
    var, isomir = mdata.mod['isomir'].var, mdata.mod['isomir']
    rows = var[var['read'] == SWITCH_READ]
    assert sorted(rows['mirna']) == ['miR-9001-5p', 'miR-9002-5p'] and set(rows['weight']) == {0.5} and set(rows['hits']) == {2}
    np.testing.assert_allclose(_dense(isomir[:, rows.index].X), [[4.0, 4.0], [4.0, 4.0]])
    unitas_totals_agree(base, mdata)


def test_a_share_that_differs_between_samples_fails_validation(tmp_path):
    _, mdata = switched(tmp_path)
    isomir = mdata.mod['isomir']
    rows = np.flatnonzero((isomir.var['read'] == SWITCH_READ).to_numpy())
    X = isomir.X.tolil()
    X[0, rows[0]], X[0, rows[1]] = 6.0, 2.0  # S1 only: the read's total stays, its shares change
    isomir.X = sp.csr_matrix(X)
    assert any("share on a feature differs between samples" in e for e in smallrna_mudata.check(mdata))


def test_the_delivered_tables_are_the_object(built, tmp_path):
    """#560: mir_counts.tsv is mod['mirna'].X for every countable feature (zeros kept), mir_features.tsv its var, and the
    isomiR tables its isomir modality; unplaced rows' variant fields are NA."""
    base, mdata = built
    out = {k: tmp_path / '{}.tsv'.format(k) for k in ('mir', 'features', 'isomir', 'anno')}
    result = subprocess.run([sys.executable, str(SCRIPTS / 'smallrna_mudata.py'), 'export', str(base / 'unitas.h5mu'),
                             '--mir-counts', str(out['mir']), '--mir-features', str(out['features']),
                             '--isomir-counts', str(out['isomir']), '--isomir-anno', str(out['anno'])], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    mirna, isomir = mdata.mod['mirna'], mdata.mod['isomir']
    mir = pd.read_csv(out['mir'], sep='\t', index_col=0, float_precision='round_trip')
    countable = mirna.var_names[(mirna.var['counted_in'].astype(str) != 'none').to_numpy()]
    assert list(mir.index) == list(countable) and list(mir.columns) == list(mdata.obs_names)
    assert np.array_equal(mir.to_numpy(), np.asarray(mirna[:, countable].X).T) and (mir.sum(axis=1) == 0).any()
    assert (mir.to_numpy() % 1 != 0).any()  # shared reads: exact fractions, not rounded
    features = pd.read_csv(out['features'], sep='\t', index_col=0, keep_default_na=False)
    assert list(features.index) == list(mirna.var_names) and 'mirbase_name' in features.columns
    assert list(features.columns) == list(smallrna_mudata.MIRNA_COLUMNS) + list(smallrna_mudata.GEOMETRY_COLUMNS)
    counts = pd.read_csv(out['isomir'], sep='\t', index_col=0, float_precision='round_trip')
    assert list(counts.index) == list(isomir.var_names) and np.array_equal(counts.to_numpy(), isomir.X.toarray().T)
    anno = pd.read_csv(out['anno'], sep='\t', index_col=0, keep_default_na=False)
    unplaced = anno['placement'] != 'placed'
    assert unplaced.any() and (anno.loc[unplaced, 'iso_5p'] == 'NA').all() and (anno.loc[~unplaced, 'iso_5p'] != 'NA').all()


def test_the_isomir_table_is_written_in_chunks(built, tmp_path):
    """#573: isomir_counts.tsv is written a block of rows at a time; blocks join to the same table."""
    _, mdata = built
    whole, parts = tmp_path / 'whole.tsv', tmp_path / 'parts.tsv'
    smallrna_mudata.write_isomir_counts(mdata, whole)
    smallrna_mudata.write_isomir_counts(mdata, parts, chunk=3)
    assert mdata.mod['isomir'].n_vars > 3 and whole.read_text() == parts.read_text()


def export_cli(h5mu, out, **optional):
    """`export` with its four required tables in `out` and the optional ones named (class_counts=True, ...); the paths."""
    paths = {k: out / '{}.tsv'.format(k) for k in ('mir_counts', 'mir_features', 'isomir_counts', 'isomir_anno')}
    paths.update({k: out / '{}.tsv'.format(k) for k, v in optional.items() if v})
    cmd = [sys.executable, str(SCRIPTS / 'smallrna_mudata.py'), 'export', str(h5mu)]
    for k, path in paths.items():
        cmd += ['--' + k.replace('_', '-'), str(path)]
    return subprocess.run(cmd, capture_output=True, text=True), paths


def read_counts(path):
    return pd.read_csv(path, sep='\t', index_col=0, float_precision='round_trip')


ALL_TABLES = dict.fromkeys(smallrna_mudata.EXPORT_OPTIONAL, True)


def test_the_class_ncrna_and_trna_tables_are_the_object(built, tmp_path):
    """#555: class_counts.tsv is mod['classes'], ncrna_counts.tsv and ncrna_features.tsv mod['ncrna'], the fragment tables
    mod['trf'] (X and layers['absolute']), and trf_counts.tsv the fragments summed per isoacceptor (#558 layout), so
    per sample it adds up to the tRNA class."""
    base, mdata = built
    result, out = export_cli(base / 'unitas.h5mu', tmp_path, **dict(ALL_TABLES, isomir_loci=False))
    assert result.returncode == 0, result.stderr
    classes, ncrna, trf = mdata.mod['classes'], mdata.mod['ncrna'], mdata.mod['trf']
    for name, mod, X in (('class_counts', classes, classes.X), ('ncrna_counts', ncrna, ncrna.X),
                         ('trf_fragment_counts', trf, trf.X), ('trf_fragment_absolute', trf, trf.layers['absolute'])):
        table = read_counts(out[name])
        assert list(table.index) == list(mod.var_names) and list(table.columns) == list(mdata.obs_names), name
        assert np.array_equal(table.to_numpy(), _dense(X).T), name
    assert read_counts(out['class_counts']).index.name == 'class_id' and read_counts(out['trf_fragment_counts']).index.name == 'trf_id'
    features = pd.read_csv(out['ncrna_features'], sep='\t', index_col=0, keep_default_na=False, dtype=str)
    assert features.index.name == 'ncrna_id'
    assert features.equals(ncrna.var[list(smallrna_mudata.NCRNA_COLUMNS)].astype(str).rename_axis('ncrna_id'))
    trna = read_counts(out['trf_counts'])
    assert trna.index.name == 'TRNA_ID' and list(trna.index) == ['mt-Tf', 'tRNA-Glu-CTC', 'tRNA-Gly-GCC']
    assert trna.to_numpy().tolist() == [[4.5, 4.5], [10.5, 11.5], [6, 6]]
    assert np.allclose(trna.sum(axis=0), _dense(classes[:, ['tRNA|nuclear', 'tRNA|mitochondrial']].X).sum(axis=1))
    families = read_counts(out['misc_rna_families'])
    assert list(families.index) == ['Y_RNA', '7SK', '7SL', 'other'] and families.to_numpy().sum() == 0  # no misc ncRNA
    assert not (tmp_path / 'isomir_loci.tsv').exists()


# misc ncRNA features (#379, #423): RNY5 without a symbol (named by its gene ID, as biocore 2.0 names it), a Y_RNA gene,
# 7SK, 7SL by the Rfam family name, and one of no family
MISC = [('misc ncRNA|ENSG00000286171', 'misc ncRNA', 'nuclear', 'ENSG00000286171', 'ENSG00000286171', 1.5),
        ('misc ncRNA|ENSG00000199200', 'misc ncRNA', 'nuclear', 'ENSG00000199200', 'Y_RNA', 3),
        ('misc ncRNA|ENSG00000283293', 'misc ncRNA', 'nuclear', 'ENSG00000283293', 'RN7SK', 2),
        ('misc ncRNA|ENSG00000196274', 'misc ncRNA', 'nuclear', 'ENSG00000196274', 'Metazoa_SRP', 0.25),
        ('misc ncRNA|ENSG00000277209', 'misc ncRNA', 'nuclear', 'ENSG00000277209', 'RPPH1', 1)]


def test_misc_rna_families_are_the_misc_ncrna_features_by_family(tmp_path):
    """#379 from the object: the misc ncRNA features by family, Y RNA by gene ID before the name (a Y RNA gene without
    a symbol); the families add up to the misc ncRNA class."""
    files = inputs(tmp_path, features=FEATURES + MISC)
    build_object(files).write(tmp_path / 'unitas.h5mu')
    result, out = export_cli(tmp_path / 'unitas.h5mu', tmp_path, misc_rna_families=True, class_counts=True)
    assert result.returncode == 0, result.stderr
    families = read_counts(out['misc_rna_families'])
    assert families.index.name == 'family' and list(families.index) == ['Y_RNA', '7SK', '7SL', 'other']
    assert families[SAMPLES[0]].tolist() == [4.5, 2, 0.25, 1]
    assert families.sum(axis=0).tolist() == read_counts(out['class_counts']).loc['misc ncRNA|nuclear'].tolist()


def test_a_table_the_object_cannot_give_stops_the_export_before_it_writes(tmp_path):
    """The tRNA tables need the trf modality, isomir_loci.tsv mod['isomir'].uns['loci']: a biocore-shaped object without
    them stops, and no table is written."""
    files = inputs(tmp_path, route='biocore')
    build_object(files, route='biocore').write(tmp_path / 'biocore.h5mu')
    for asked, lacking in (({'trf_counts': True}, 'no trf modality for trf_counts.tsv'),
                           ({'isomir_loci': True}, "no mod['isomir'].uns['loci'] for isomir_loci.tsv"),
                           ({'spikein_counts': True}, 'no spikein modality for spikein_counts.tsv')):
        out = tmp_path / next(iter(asked))
        out.mkdir()
        result, _ = export_cli(tmp_path / 'biocore.h5mu', out, class_counts=True, **asked)
        assert result.returncode != 0 and lacking in result.stderr, result.stderr
        assert list(out.iterdir()) == []
    result, out = export_cli(tmp_path / 'biocore.h5mu', tmp_path, class_counts=True, ncrna_counts=True, ncrna_features=True,
                             misc_rna_families=True)
    assert result.returncode == 0, result.stderr
    assert 'no annotation|unaligned' in read_counts(out['class_counts']).index


def test_isomir_loci_is_the_objects_loci_table(tmp_path):
    """#628: isomir_loci.tsv is mod['isomir'].uns['loci'] as is, with a column beyond the contract's (#639 review)."""
    files = inputs(tmp_path, route='biocore')
    mdata = build_object(files, route='biocore')
    stored = loci_of(mdata).assign(source='bowtie2')
    mdata.mod['isomir'].uns['loci'] = stored
    mdata.write(tmp_path / 'biocore.h5mu')
    result, out = export_cli(tmp_path / 'biocore.h5mu', tmp_path, isomir_loci=True)
    assert result.returncode == 0, result.stderr
    loci = pd.read_csv(out['isomir_loci'], sep='\t', dtype=str, keep_default_na=False)
    assert list(loci.columns) == list(smallrna_mudata.LOCI_COLUMNS) + ['source']
    assert loci.to_numpy().tolist() == stored.astype(str).to_numpy().tolist()


def test_loci_set_to_none_are_no_loci_for_the_export(tmp_path):
    """#639 review: uns['loci'] None passes the validator as no loci, so asking for isomir_loci.tsv stops before writing."""
    files = inputs(tmp_path, route='biocore')
    mdata = build_object(files, route='biocore')
    mdata.mod['isomir'].uns['loci'] = None
    out = tmp_path / 'out'
    out.mkdir()
    names = ('mir_counts', 'mir_features', 'isomir_counts', 'isomir_anno', 'isomir_loci')
    with pytest.raises(smallrna_mudata.ExportError, match=r"no mod\['isomir'\].uns\['loci'\] for isomir_loci.tsv"):
        smallrna_mudata.export(mdata, *(str(out / (name + '.tsv')) for name in names[:4]), isomir_loci=str(out / 'isomir_loci.tsv'))
    assert list(out.iterdir()) == []


def test_mirna_loci_is_the_objects_genome_loci_table(built, tmp_path):
    """#556: mirna_loci.tsv is mod['mirna'].uns['mirna_loci'] as stored, the positions as integers."""
    base, mdata = built
    result, out = export_cli(base / 'unitas.h5mu', tmp_path, mirna_loci=True)
    assert result.returncode == 0, result.stderr
    loci = pd.read_csv(out['mirna_loci'], sep='\t', dtype=str, keep_default_na=False)
    stored = mdata.mod['mirna'].uns['mirna_loci']
    assert list(loci.columns) == list(mirgff3.MIRNA_LOCI_COLUMNS) and len(loci)
    assert loci.to_numpy().tolist() == stored.astype(str).to_numpy().tolist()


def mirgenedb_object(files):
    """The fixture's object as from a MirGeneDB reference: no miRBase names or hairpins, and no genome loci."""
    mdata = build_object(files)
    mdata.mod['mirna'].uns['hairpins'] = mdata.mod['mirna'].uns['hairpins'].assign(mirbase_hairpins='', hairpin_accessions='')
    for column in ('mirbase_name', 'mirbase_hairpins', 'hairpin_accessions'):
        set_var(mdata, 'mirna', column, '')
    del mdata.mod['mirna'].uns['mirna_loci']
    mdata.uns['reference'] = {'mirna_database': 'mirgenedb', 'mirna_release': '3.0'}
    return refresh_geometry(mdata)


def test_a_mirgenedb_object_gives_no_genome_loci(tmp_path):
    """#556: only a miRBase object has the loci table; asking a MirGeneDB object for mirna_loci.tsv stops before
    anything is written, and its export without it runs."""
    mirgenedb_object(inputs(tmp_path)).write(tmp_path / 'mirgenedb.h5mu')
    out = tmp_path / 'out'
    out.mkdir()
    result, _ = export_cli(tmp_path / 'mirgenedb.h5mu', out, class_counts=True, mirna_loci=True)
    assert result.returncode != 0 and "no mod['mirna'].uns['mirna_loci'] for mirna_loci.tsv" in result.stderr, result.stderr
    assert list(out.iterdir()) == []
    result, written = export_cli(tmp_path / 'mirgenedb.h5mu', out, class_counts=True)
    assert result.returncode == 0, result.stderr
    assert sorted(p.name for p in out.iterdir()) == sorted(p.name for p in written.values())


# The report logs (#664): one per sample for the report's gcf_smallrna module (gcfntnu/gcf-multiqc#13, log version 1),
# from the object, checked against the reads the trim route passed on (its report, not the object).

def whole_classes(mdata, row):
    """The fixture's classes add up to fractions; a trim route passes on whole reads, so `row` takes the difference."""
    classes = mdata.mod['classes']
    x = _dense(classes.X).astype(float)
    x[:, list(classes.var_names).index(row)] += np.ceil(x.sum(axis=1)) - x.sum(axis=1)
    classes.X = sp.csr_matrix(x) if sp.issparse(classes.X) else x
    assert smallrna_mudata.check(mdata) == []
    return [int(n) for n in x.sum(axis=1)]


def write_trim_report(path, trim, reads):
    """A trim route's report of `reads` passed on: the merged cutadapt or fastp report, or with skip the number."""
    if trim == 'cutadapt':
        path.write_text(json.dumps({'tag': smallrna_mudata.CUTADAPT_TAG, 'read_counts': {'input': reads + 7, 'output': reads}}))
    elif trim == 'fastp':
        path.write_text(json.dumps({'summary': {'before_filtering': {'total_reads': reads + 7}, 'after_filtering': {'total_reads': reads}}}))
    else:
        path.write_text('{}\n'.format(reads))
    return path


def export_logs(h5mu, out, trim, reads, samples=SAMPLES):
    """`export` with the tables the logs repeat and --report-logs out/logs, from trim reports of `reads` in out/trim."""
    (out / 'trim').mkdir(parents=True)
    reports = [write_trim_report(out / 'trim' / (s + ('.reads' if trim == 'skip' else '.json')), trim, n) for s, n in zip(samples, reads)]
    tables = {k: out / '{}.tsv'.format(k) for k in ('mir_counts', 'mir_features', 'isomir_counts', 'isomir_anno', 'class_counts', 'misc_rna_families')}
    cmd = [sys.executable, str(SCRIPTS / 'smallrna_mudata.py'), 'export', str(h5mu)]
    for k, path in tables.items():
        cmd += ['--' + k.replace('_', '-'), str(path)]
    cmd += ['--report-logs', str(out / 'logs'), '--trim-route', trim, '--trim-reports'] + [str(p) for p in reports]
    cmd += ['--report-samples'] + list(samples)
    return subprocess.run(cmd, capture_output=True, text=True), tables


@pytest.mark.parametrize('route, trim, row', [('unitas', 'cutadapt', 'no annotation|unannotated'),
                                              ('biocore', 'fastp', 'no annotation|unaligned')])
def test_the_report_logs_are_the_delivered_tables(tmp_path, route, trim, row):
    """Each sample's log has the classes and misc ncRNA families of class_counts.tsv and misc_rna_families.tsv, the
    miRNA statistics of mir_counts.tsv, the filtered reads of its trim report, which the classes add up to, and who
    counted the spike-ins exactly when there is a spike-in class (UNITAS here counts them itself)."""
    mdata = build_object(inputs(tmp_path / 'in', route=route), route=route)
    reads = whole_classes(mdata, row)
    mdata.write(tmp_path / 'route.h5mu')
    result, tables = export_logs(tmp_path / 'route.h5mu', tmp_path / 'out', trim, reads)
    assert result.returncode == 0, result.stderr
    classes, families, mir = (read_counts(tables[k]) for k in ('class_counts', 'misc_rna_families', 'mir_counts'))
    assert sorted(p.name for p in (tmp_path / 'out/logs').iterdir()) == sorted(s + '.smallrna.json' for s in SAMPLES)
    for sample, n in zip(SAMPLES, reads):
        log = json.loads((tmp_path / 'out/logs' / (sample + '.smallrna.json')).read_text())
        assert (log['tag'], log['version'], log['route'], log['sample'], log['filtered_reads']) == (smallrna_mudata.REPORT_TAG, 1, route, sample, n)
        assert log['classes'] == [[c, v] for c, v in classes[sample].items()] and sum(v for _, v in log['classes']) == n
        assert log['misc_rna_families'] == [[f, v] for f, v in families[sample].items()]
        assert np.isclose(log['mirna_table_reads'], mir[sample].sum()) and 0 < log['mirna_table_reads'] <= classes.loc['miRNA', sample]
        assert log['mirna_detected'] == {'3': int((mir[sample] >= 3).sum()), '10': int((mir[sample] >= 10).sum())}
        assert np.isclose(log['mirna_top10_reads'], mir[sample].nlargest(10).sum())
        assert log.get('spikein_counted_by') == ('route' if route == 'unitas' else None)
        assert all(isinstance(v, int) for v in log['mirna_detected'].values())


def test_spikeins_removed_before_the_route_are_counted_by_the_filter_in_the_logs(tmp_path):
    """#574: with the bowtie spike-in filter the spike-in class is the filter's, and the logs say so."""
    files = dict(inputs(tmp_path, route='biocore'), **write_spikeins(tmp_path), spikein_prefiltered=True)
    mdata = build_object(files, route='biocore')
    totals = _dense(mdata.mod['classes'].X).sum(axis=1)
    logs = smallrna_mudata.report_logs(mdata, dict(zip(SAMPLES, totals)))
    assert [logs[s]['spikein_counted_by'] for s in SAMPLES] == ['spike-in filter'] * len(SAMPLES)
    with pytest.raises(smallrna_mudata.ExportError, match='the trim reports are of samples'):
        smallrna_mudata.report_logs(mdata, dict(zip(SAMPLES[:1], totals)))


def test_classes_that_do_not_add_up_to_the_filtered_reads_stop_the_export_before_it_writes(tmp_path):
    """A sample whose classes are not the reads its trim route passed on stops the export (the report would stop on
    it), and nothing is written; within the report's tolerance it passes."""
    mdata = build_object(inputs(tmp_path / 'in'))
    reads = whole_classes(mdata, 'no annotation|unannotated')
    mdata.write(tmp_path / 'unitas.h5mu')
    result, _ = export_logs(tmp_path / 'unitas.h5mu', tmp_path / 'out', 'skip', [reads[0], reads[1] + 1])
    assert result.returncode != 0
    assert "the classes do not add up to the trim route's reads after filtering: {} (classes {}, filtered reads {})".format(
        SAMPLES[1], reads[1], reads[1] + 1) in result.stderr, result.stderr
    assert sorted(p.name for p in (tmp_path / 'out').iterdir()) == ['trim']
    logs = smallrna_mudata.report_logs(mdata, {SAMPLES[0]: reads[0] * (1 + 1e-7), SAMPLES[1]: reads[1]})
    assert logs[SAMPLES[0]]['filtered_reads'] == reads[0] * (1 + 1e-7)


@pytest.mark.parametrize('trim, text, message', [
    ('cutadapt', json.dumps({'tag': 'Cutadapt report', 'read_counts': {'output': 5}}), 'not a merged cutadapt report'),
    ('fastp', json.dumps({'summary': {'before_filtering': {'total_reads': 5}}}), 'no reads after filtering in this fastp report'),
    ('fastp', json.dumps({'summary': {'after_filtering': {'total_reads': 5.5}}}), 'gives 5.5 reads after filtering, not a count'),
    ('skip', '12 reads\n', "gives '12 reads' reads after filtering, not a count")])
def test_the_filtered_reads_come_from_the_trim_routes_report(tmp_path, trim, text, message):
    """cutadapt: the merged report's read_counts.output; fastp: the merged report's reads after filtering; skip: the
    number of reads passed on unchanged. Anything else stops."""
    for route, reads in (('cutadapt', 11), ('fastp', 12), ('skip', 13)):
        path = write_trim_report(tmp_path / route, route, reads)
        assert smallrna_mudata.filtered_reads(path, route) == reads
    bad = tmp_path / 'bad'
    bad.write_text(text)
    with pytest.raises(smallrna_mudata.ExportError, match=message):
        smallrna_mudata.filtered_reads(bad, trim)

def test_isoacceptor_rows_of_trna_features():
    """trf_counts.tsv rows: a nuclear tRNA's isoacceptor; a mitochondrial tRNA by name (rat's GenBank accession, #627),
    by gene ID without a name; a nuclear name of another form stops."""
    assert smallrna_mudata.isoacceptor('tRNA-iMet-CAT-1-1', '', 'nuclear') == 'tRNA-iMet-CAT'
    assert smallrna_mudata.isoacceptor('tRNA-Undet-NNN-1-1', '', 'nuclear') == 'tRNA-Undet-NNN'
    assert smallrna_mudata.isoacceptor('AY172581.1', 'ENSRNOG00000029070', 'mitochondrial') == 'AY172581.1'
    assert smallrna_mudata.isoacceptor('', 'ENSMUSG00000064336', 'mitochondrial') == 'ENSMUSG00000064336'
    with pytest.raises(smallrna_mudata.ExportError, match="cannot place the nuclear tRNA 'Trna-x'"):
        smallrna_mudata.isoacceptor('Trna-x', '', 'nuclear')


@pytest.mark.parametrize('name, gene_id, expected', [
    ('RNY1', 'ENSG00000201098', 'Y_RNA'), ('Rny3', '', 'Y_RNA'), ('Y_RNA', 'ENSG00000199200', 'Y_RNA'),
    ('ENSG00000286171', 'ENSG00000286171', 'Y_RNA'),  # RNY5: no symbol, named by its gene ID
    ('Rny1', 'ENSMUSG00000138036.1', 'Y_RNA'),  # a versioned ID
    ('RN7SK', '', '7SK'), ('7SK', '', '7SK'), ('RN7SL1', '', '7SL'), ('Metazoa_SRP', '', '7SL'), ('Rn7s1', '', '7SL'),
    ('RPPH1', '', 'other'), ('VTRNA1-1', '', 'other'), ('', '', 'other')])
def test_misc_ncrna_family_by_y_rna_gene_then_name_prefix(name, gene_id, expected):
    """#379: Y RNA by gene ID first (rna_classes.Y_RNA_GENES), then by name prefix, the first match counting."""
    import rna_classes
    assert smallrna_mudata.family(name, gene_id, rna_classes.Y_RNA_GENES) == expected


# Read lengths (#666): mod['lengths'] from the routes' length tables, the validator's sums and the report logs' fields.

def write_lengths(files):
    """The fixture's reads by length, as the routes write them (unitas_ncrna.LENGTH_COLUMNS): each class row of the
    totals two thirds at 18 + its position and a third at 40, the misc ncRNA features by family the same way (at the
    misc ncRNA row's length); with spike-ins counted before the route, their row in the filter's table instead. `files`
    with the tables added."""
    import rna_classes
    import rna_families
    base = Path(files['totals']).parent
    with open(files['totals'], newline='') as fh:
        totals = list(csv.DictReader(fh, delimiter='\t'))
    rows = list(dict.fromkeys((r['class'], r['part']) for r in totals))
    with open(files['ncrna_features'], newline='') as fh:
        features = {r['feature_id']: r for r in csv.DictReader(fh, delimiter='\t')}
    with open(files['ncrna_counts'], newline='') as fh:
        counts = list(csv.DictReader(fh, delimiter='\t'))
    header = '\t'.join(smallrna_mudata.LENGTH_INPUT)
    lines, misc = [header], rows.index(('misc ncRNA', 'nuclear')) if ('misc ncRNA', 'nuclear') in rows else None
    split = lambda sample, kind, row, n, at: ['{}\t{}\t{}\t{}\t{!r}'.format(sample, kind, row, length, part)  # noqa: E731
                                              for length, part in ((at, float(n) * 2 / 3), (40, float(n) / 3)) if part]
    for r in totals:
        key = (r['class'], r['part'])
        lines += split(r['sample'], 'class', key[0] if not key[1] else '{}|{}'.format(*key), r['count'], 18 + rows.index(key))
    by_family = collections.Counter()
    for r in counts:
        f = features[r['feature_id']]
        if f['class'] == 'misc ncRNA':
            by_family[(r['sample'], rna_families.family(f['name'], f['gene_id'], rna_classes.Y_RNA_GENES))] += float(r['count'])
    for (sample, name), n in sorted(by_family.items()):
        lines += split(sample, 'family', name, n, 18 + misc)
    (base / 'lengths.tsv').write_text('\n'.join(lines) + '\n')
    files = dict(files, lengths=base / 'lengths.tsv')
    if files.get('spikein_prefiltered'):
        with open(files['spikein_counts'], newline='') as fh:
            table = list(csv.reader(fh, delimiter='\t'))
        spike = [header] + [line for j, sample in enumerate(table[0][1:], 1)
                            for line in split(sample, 'class', 'spike-in', sum(float(r[j]) for r in table[1:]), 22)]
        (base / 'spikein_lengths.tsv').write_text('\n'.join(spike) + '\n')
        files['spikein_lengths'] = base / 'spikein_lengths.tsv'
    return files


def length_inputs(base, route):
    """A route's inputs with misc ncRNA features and the reads by length; biocore with spike-ins counted before it."""
    files = inputs(base, route=route, features=FEATURES + MISC)
    if route == 'biocore':
        files = dict(files, **write_spikeins(base), spikein_prefiltered=True)
    return write_lengths(files)


@pytest.mark.parametrize('route', ['unitas', 'biocore'])
def test_the_lengths_modality_holds_each_class_and_family_by_read_length(tmp_path, route):
    """#666: mod['lengths'], last, over the shared obs as text: a feature per class row or misc ncRNA family and length
    (`<kind>|<row>|<length>`), the class rows in mod['classes'] order, then the families, each by length; sparse. With
    spike-ins counted before the route (biocore here) their row comes from the filter's table. Contract version 2 (#704)."""
    files = length_inputs(tmp_path, route)
    result = build_cli(files, tmp_path / 'route.h5mu', route=route)
    assert result.returncode == 0, result.stderr
    mdata = mudata.read_h5mu(tmp_path / 'route.h5mu')
    assert list(mdata.mod)[-1] == 'lengths' and smallrna_mudata.check(mdata) == [] and mdata.uns['contract']['version'] == '3'
    lengths, classes = mdata.mod['lengths'], mdata.mod['classes']
    assert sp.issparse(lengths.X) and lengths.X.dtype == np.float64
    assert list(lengths.obs_names) == SAMPLES and smallrna_mudata.same_values(lengths.obs, mdata.obs)
    assert all(isinstance(v, str) for c in lengths.obs.columns for v in lengths.obs[c].astype(object))
    var = lengths.var
    with_reads = [c for j, c in enumerate(classes.var_names) if _dense(classes.X)[:, j].any()]
    assert list(dict.fromkeys(var.loc[var['kind'] == 'class', 'row'])) == with_reads
    assert list(dict.fromkeys(var.loc[var['kind'] == 'family', 'row'])) == ['Y_RNA', '7SK', '7SL', 'other']
    assert list(var_names_of(lengths)[:2]) == ['class|miRNA|18', 'class|miRNA|40']
    x = pd.DataFrame(_dense(lengths.X), index=SAMPLES, columns=lengths.var_names)
    spikein = _dense(classes[:, 'spike-in'].X).ravel()
    at = 22 if route == 'biocore' else 18 + list(classes.var_names).index('spike-in')
    assert np.allclose(x['class|spike-in|{}'.format(at)] + x['class|spike-in|40'], spikein)
    assert np.allclose(x.filter(like='family|Y_RNA|').sum(axis=1), 4.5 + np.zeros(len(SAMPLES)))


def var_names_of(mod):
    return pd.Index(mod.var_names)


def move(mdata, source, target, value=1.0, sample=0):
    """Moves `value` reads of a sample from one feature of mod['lengths'] to another (target None: adds them)."""
    lengths = mdata.mod['lengths']
    x = _dense(lengths.X).copy()
    names = list(lengths.var_names)
    x[sample, names.index(source)] -= value if target else -value
    if target:
        x[sample, names.index(target)] += value
    lengths.X = sp.csr_matrix(x)
    return smallrna_mudata.check(mdata)


def test_lengths_that_do_not_add_up_break_the_contract(tmp_path):
    """Per sample each class row's lengths add up to it in mod['classes'], each family's to misc_rna_families.tsv, and at
    each length the families to the misc ncRNA rows; the features keep the writer's names and order."""
    files = length_inputs(tmp_path, 'unitas')
    misc = 18 + list(build_object(files).mod['classes'].var_names).index('misc ncRNA|nuclear')
    cases = [(('class|miRNA|18', None), ["lengths: the lengths of ['miRNA'] do not add up to mod['classes']"]),
             (('family|Y_RNA|{}'.format(misc), 'family|Y_RNA|40'),
              ['lengths: at some length the misc ncRNA families do not add up to the misc ncRNA class rows']),
             (('family|7SK|{}'.format(misc), 'family|Y_RNA|{}'.format(misc)),
              ["lengths: the lengths of the families ['Y_RNA', '7SK'] do not add up to misc_rna_families"]),
             (('class|tRNA|nuclear|40', 'class|tRNA|mitochondrial|40'),
              ["lengths: the lengths of ['tRNA|nuclear', 'tRNA|mitochondrial'] do not add up to mod['classes']"])]
    for (source, target), errors in cases:
        assert move(build_object(files), source, target) == errors, (source, target)
    mdata = build_object(files)
    mdata.mod['lengths'] = mdata.mod['lengths'][:, ::-1].copy()
    assert smallrna_mudata.check(mdata)[0].startswith('lengths: features must be <kind>|<row>|<length>, once each')


def test_lengths_stored_as_other_than_whole_numbers_break_the_contract(tmp_path):
    """var['length'] must be an integer column: a cast would read 22.5 as 22 (#682 review)."""
    mdata = build_object(length_inputs(tmp_path, 'unitas'))
    var = mdata.mod['lengths'].var
    var['length'] = var['length'].astype('float64')
    var.iloc[0, var.columns.get_loc('length')] += 0.5
    assert smallrna_mudata.check(mdata)[0] == "lengths: var['length'] must be an integer column, got float64"


def test_the_logs_read_lengths_stored_with_duplicate_and_unsorted_cells(tmp_path):
    """The export does not assume a canonical CSR (#682 review): a cell stored as two entries, in reverse order, gives
    the same logs as its canonical form, and the object is left as it was."""
    mdata = build_object(length_inputs(tmp_path, 'unitas'))
    expected = smallrna_mudata.report_lengths(mdata)
    X = sp.csr_matrix(mdata.mod['lengths'].X)
    data, indices, indptr = [], [], [0]
    for i in range(X.shape[0]):
        cells = list(zip(X.indices[X.indptr[i]:X.indptr[i + 1]], X.data[X.indptr[i]:X.indptr[i + 1]]))
        for j, value in reversed(cells):
            data += [value / 4, value * 3 / 4]
            indices += [j, j]
        indptr.append(len(data))
    stored = sp.csr_matrix((np.array(data), np.array(indices), np.array(indptr)), shape=X.shape)
    assert not stored.has_canonical_format
    mdata.mod['lengths'].X = stored
    assert smallrna_mudata.check(mdata) == []
    assert smallrna_mudata.report_lengths(mdata) == expected
    assert mdata.mod['lengths'].X is stored and not stored.has_canonical_format and len(stored.data) == 2 * X.nnz


@pytest.mark.parametrize('change, message', [
    (lambda files: dict(files, spikein_lengths=None), 'come from the spike-in filter (--spikein-lengths)'),
    (lambda files: dict(files, lengths=None), 'come from the spike-in filter (--spikein-lengths), beside the route'),
    (lambda files: edit(files, 'lengths', 'S2\tclass\tsnRNA|nuclear\t20\t1.0'), "rows neither of mod['classes'] nor a misc ncRNA family: ['snRNA|nuclear']"),
    (lambda files: edit(files, 'lengths', 'S2\tclass\tspike-in\t22\t1.0'), "the spike-in row's lengths come from the spike-in filter's table"),
    (lambda files: edit(files, 'lengths', 'S2\tfamily\tother\t0\t1.0'), "lengths must be positive whole numbers, got ['0']"),
    (lambda files: edit(files, 'lengths', 'S2\tclass\tmiRNA\t40\t1.0'), 'class miRNA at length 40 of sample S2 twice')])
def test_the_writer_stops_on_lengths_it_cannot_place(tmp_path, change, message):
    files = change(length_inputs(tmp_path, 'biocore'))
    result = build_cli(files, tmp_path / 'b.h5mu', route='biocore')
    assert result.returncode != 0 and message in result.stderr, result.stderr


def edit(files, key, line):
    path = Path(files[key])
    path.write_text(path.read_text() + line + '\n')
    return files


@pytest.mark.parametrize('route, trim, row', [('unitas', 'cutadapt', 'no annotation|unannotated'),
                                              ('biocore', 'fastp', 'no annotation|unaligned')])
def test_the_report_logs_carry_the_lengths(tmp_path, route, trim, row):
    """With mod['lengths'] each log has `lengths` for every class ({} for a class without reads in the sample) and
    `misc_rna_family_lengths` for the four families, lengths as decimal text, ascending, adding up to the log's classes
    and families, and at each length the families to the misc ncRNA classes (gcf-multiqc's log version 1 checks)."""
    mdata = build_object(length_inputs(tmp_path / 'in', route), route=route)
    classes, lengths = mdata.mod['classes'], mdata.mod['lengths']
    x, lx = _dense(classes.X).astype(float), _dense(lengths.X).astype(float)
    difference = np.ceil(x.sum(axis=1)) - x.sum(axis=1)  # whole reads, as a trim route passes on (whole_classes)
    x[:, list(classes.var_names).index(row)] += difference
    lx[:, list(lengths.var_names).index('class|{}|40'.format(row))] += difference
    classes.X, lengths.X = x, sp.csr_matrix(lx)
    assert smallrna_mudata.check(mdata) == []
    mdata.write(tmp_path / 'route.h5mu')
    result, _ = export_logs(tmp_path / 'route.h5mu', tmp_path / 'out', trim, [int(n) for n in x.sum(axis=1)])
    assert result.returncode == 0, result.stderr
    for sample in SAMPLES:
        log = json.loads((tmp_path / 'out/logs' / (sample + '.smallrna.json')).read_text())
        assert list(log['lengths']) == [c for c, _ in log['classes']]
        assert list(log['misc_rna_family_lengths']) == ['Y_RNA', '7SK', '7SL', 'other']
        for field, rows in (('lengths', log['classes']), ('misc_rna_family_lengths', log['misc_rna_families'])):
            for name, reads in rows:
                histogram = log[field][name]
                assert all(k == str(int(k)) and int(k) >= 1 for k in histogram)
                assert [int(k) for k in histogram] == sorted(int(k) for k in histogram)
                assert np.isclose(sum(histogram.values()), reads) and (histogram == {}) == (reads == 0)
        misc = [c for c, _ in log['classes'] if c.split('|')[0] == 'misc ncRNA']
        for n in {k for h in log['misc_rna_family_lengths'].values() for k in h}:
            assert np.isclose(sum(h.get(n, 0) for h in log['misc_rna_family_lengths'].values()),
                              sum(log['lengths'][c].get(n, 0) for c in misc))
    assert json.loads((tmp_path / 'out/logs' / (SAMPLES[1] + '.smallrna.json')).read_text())['lengths']['snoRNA|nuclear'] == {}


def test_the_export_and_the_routes_file_families_by_one_rule():
    """#666: misc_rna_families.tsv and the routes' read lengths by family (unitas_ncrna.py, and biocore_lengths.py
    through unitas_ncrna.family_lengths) take the one copy in rna_families.py, so their families agree at every length."""
    import rna_families
    import unitas_ncrna
    assert smallrna_mudata.family is rna_families.family and smallrna_mudata.FAMILY_NAMES is rna_families.FAMILY_NAMES
    assert unitas_ncrna.rna_families is rna_families


# sheet values a reader could type: numbers, booleans, a missing-value word, a comparison, an exponent and a gap
WRITTEN = {'batch': ['010', '1.50'], 'flag': ['true', 'no'], 'note': ['NA', '<5'], 'dose': ['1e3', '']}


def add_written_columns(sheet):
    lines = sheet.read_text().splitlines()
    lines = [lines[0] + ''.join('\t' + k for k in WRITTEN)] + [
        line + ''.join('\t' + v[i] for v in WRITTEN.values()) for i, line in enumerate(lines[1:3])]
    sheet.write_text('\n'.join(lines) + '\n')


def test_sheet_values_are_kept_as_written_through_the_file(tmp_path):
    """#604: no type is inferred, so values that look like numbers, booleans or missing values come back as written,
    in the shared obs and in each modality's obs, from mudata's and from anndata's reader alike."""
    files = inputs(tmp_path)
    add_written_columns(files['sample_info'])
    result = build_cli(files, tmp_path / 'unitas.h5mu')
    assert result.returncode == 0, result.stderr
    mdata = mudata.read_h5mu(tmp_path / 'unitas.h5mu')
    for obs in (mdata.obs, mdata.mod['mirna'].obs, mudata.read_h5ad(tmp_path / 'unitas.h5mu', 'isomir').obs):
        for column, values in WRITTEN.items():
            assert obs[column].astype(object).tolist() == values, column
    assert smallrna_mudata.check(mdata) == []


def test_sample_ids_are_read_as_written(tmp_path):
    write_sheet(tmp_path / 'ids.tsv', samples=['007', '8'])
    assert list(smallrna_mudata.sample_obs(tmp_path / 'ids.tsv', ['007', '8']).index) == ['007', '8']


def test_the_placement_window_is_the_one_the_reads_were_placed_in(built, tmp_path):
    """The window bounds the offsets and tails a placed row can have, so the object records it, from the mirGFF3 header
    (the file's own record of its placement), as whole numbers that read back from the file."""
    base, mdata = built
    window = {k: v.item() if hasattr(v, 'item') else v for k, v in dict(mdata.uns['placement_window']).items()}
    assert window == {'max_offset': 3, 'max_added': 3, 'max_substitutions': 1} and all(isinstance(v, int) for v in window.values())
    # as a written object reads back (other tests change the shared one), the window is valid
    assert smallrna_mudata.check(mudata.read_h5mu(base / 'unitas.h5mu')) == []
    files = inputs(tmp_path)
    gff = files['gff'].read_text()
    # a file placed in another window: the object records the file's, not this code's constants
    (tmp_path / 'wider.gff').write_text(gff.replace('MAX_OFFSET 3, MAX_ADDED 3', 'MAX_OFFSET 5, MAX_ADDED 4'))
    other = build_object(dict(files, gff=tmp_path / 'wider.gff'))
    assert smallrna_mudata.check(other) == []
    assert dict(other.uns['placement_window']) == {'max_offset': 5, 'max_added': 4, 'max_substitutions': 1}
    # two window lines that disagree: the build stops, whichever comes last (#580 review)
    (tmp_path / 'twice.gff').write_text(gff.replace('## COLDATA', '## PLACEMENT: x, MAX_OFFSET 5, MAX_ADDED 3, MAX_SUBSTITUTIONS 1\n## COLDATA', 1))
    result = build_cli(dict(files, gff=tmp_path / 'twice.gff'), tmp_path / 'x.h5mu')
    assert result.returncode != 0 and "header line 'PLACEMENT' is repeated" in result.stderr and not (tmp_path / 'x.h5mu').exists()
    # without the header line the build stops and writes nothing
    (tmp_path / 'none.gff').write_text(''.join(line for line in gff.splitlines(True) if not line.startswith('## PLACEMENT')))
    result = build_cli(dict(files, gff=tmp_path / 'none.gff'), tmp_path / 'x.h5mu')
    assert result.returncode != 0 and 'no placement window in the header' in result.stderr and not (tmp_path / 'x.h5mu').exists()


def test_build_stops_on_unresolved_samples(tmp_path):
    files = inputs(tmp_path)
    write_sheet(tmp_path / 'other.tsv', samples=['S1', 'S9'])
    result = build_cli(dict(files, sample_info=tmp_path / 'other.tsv'), tmp_path / 'x.h5mu')
    assert result.returncode != 0 and "no row for samples ['S2']" in result.stderr and not (tmp_path / 'x.h5mu').exists()
    (tmp_path / 'one.tsv').write_text(''.join(line for line in files['totals'].read_text().splitlines(True) if not line.startswith('S2')))
    result = build_cli(dict(files, totals=tmp_path / 'one.tsv'), tmp_path / 'x.h5mu')
    assert result.returncode != 0 and 'no classes for sample S2' in result.stderr
    write_sheet(tmp_path / 'nor1.tsv', drop_r1=True)  # the file columns are not needed
    result = build_cli(dict(files, sample_info=tmp_path / 'nor1.tsv'), tmp_path / 'x.h5mu')
    assert result.returncode == 0, result.stderr


def errors_after(mdata, change):
    change(mdata)
    return ' | '.join(smallrna_mudata.check(mdata))


def refresh_geometry(mdata):
    """mod['mirna'].var's reference geometry (#704) recomputed, as the writer computes it, after a test edits the
    features, hairpins or loci; returns the object."""
    mirna = mdata.mod['mirna']
    geometry = smallrna_mudata.reference_geometry(mirna.var, mirna.uns['hairpins'], mirna.uns.get('mirna_loci'),
                                                  int(mdata.uns['placement_window']['max_offset']))
    var = mirna.var.copy()
    var[list(geometry.columns)] = geometry
    mirna.var = var
    return mdata


def set_var(mdata, mod, column, values):
    var = mdata.mod[mod].var.copy()
    var[column] = values
    mdata.mod[mod].var = var


def set_obs(mdata, holders, column, add):
    for holder in holders:
        obs = holder.obs.copy()
        obs[column] = obs[column] + add
        holder.obs = obs


def set_all_obs(mdata, column, values):
    for holder in [mdata] + list(mdata.mod.values()):
        obs = holder.obs.copy()
        obs[column] = pd.Series(values, index=obs.index, dtype=object)
        holder.obs = obs


def set_x(mdata, mod, value):
    x = mdata.mod[mod].X.copy()
    if sp.issparse(x):
        x.data[0] = value
    else:
        x[0, 0] = value
    mdata.mod[mod].X = x


def first_row_as_second(mdata):
    var = mdata.mod['isomir'].var.copy()
    for column in ('read', 'mirna'):
        values = var[column].astype(str).tolist()
        values[1] = values[0]
        var[column] = values
    mdata.mod['isomir'].var = var


def set_layer(mdata, layer, value):
    values = np.asarray(mdata.mod['mirna'].layers[layer]).copy()
    values[0, 0] += value
    mdata.mod['mirna'].layers[layer] = values


@pytest.mark.parametrize('change, message', [
    (lambda m: setattr(m.mod['mirna'], 'X', m.mod['mirna'].X.astype('float32')), 'mirna: X must be float64'),
    (lambda m: set_layer(m, 'canonical', 1.0), "layers['canonical'] is not the sum of the isomiRs"),
    (lambda m: set_layer(m, 'all_forms', -1.0), "layers['all_forms'] is not the sum"),
    (lambda m: m.mod['mirna'].layers.pop('templated'), "mirna: layers lack ['templated']"),
    (lambda m: m.mod['mirna'].__setattr__('X', np.asarray(m.mod['mirna'].layers['all_forms']).copy()), 'X must equal its default layer'),
    (lambda m: m.uns.__setitem__('mirna_default_layer', 'raw'), "uns['mirna_default_layer'] must name a layer"),
    (lambda m: set_var(m, 'isomir', 'mirna', ['unknown'] + list(m.mod['isomir'].var['mirna'][1:])), "var['mirna'] not in the mirna features"),
    (lambda m: set_var(m, 'mirna', 'name', [None] + list(m.mod['mirna'].var['name'][1:])), 'mirna: var has missing values'),
    (lambda m: setattr(m.mod['isomir'], 'X', np.asarray(m.mod['isomir'].X.todense())), 'isomir: X must be sparse'),
    (lambda m: set_var(m, 'isomir', 'hits', m.mod['isomir'].var['hits'] + 1), "var['hits'] must be the number of rows"),
    (lambda m: set_var(m, 'isomir', 'weight', m.mod['isomir'].var['weight'] * 0.5), "weights must add up to 1"),
    (lambda m: set_var(m, 'isomir', 'iso_5p', m.mod['isomir'].var['iso_5p'].fillna(0)), 'a row without placement has variant fields'),
    (lambda m: set_var(m, 'isomir', 'variant', m.mod['isomir'].var['variant'].where(m.mod['isomir'].var['placement'] != 'placed')),
     'a placed row has missing variant fields'),
    (lambda m: set_var(m, 'mirna', 'counted_in', ['all_forms'] * m.mod['mirna'].n_vars), "var['counted_in'] must be all or none for a mature"),
    (lambda m: set_var(m, 'mirna', 'counted_in', ['none'] * m.mod['mirna'].n_vars), 'must name, in same_sequence, the feature that counts'),
    # the whole identical-sequence group in no layer: the delivered table would drop the sequence (also with zero counts)
    (lambda m: set_var(m, 'mirna', 'counted_in', ['none' if n == 'miR-9003b-3p' else c for n, c in m.mod['mirna'].var['counted_in'].items()]),
     "must name, in same_sequence, the feature that counts its sequence: ['miR-9003a-3p', 'miR-9003b-3p']"),
    # a mature in no layer naming a counted mature of another sequence: the delivered table would drop its sequence
    (lambda m: set_var(m, 'mirna', 'sequence', [s + 'A' if n == 'miR-9003b-3p' else s for n, s in m.mod['mirna'].var['sequence'].items()]),
     "must name, in same_sequence, the feature that counts its sequence: ['miR-9003a-3p']"),
    (lambda m: set_var(m, 'mirna', 'counted_in', [{'miR-9003a-3p': 'all', 'miR-9003b-3p': 'none'}.get(n, c) for n, c in m.mod['mirna'].var['counted_in'].items()]),
     'a feature counted in no layer (counted_in none) has counts'),
    # both members of an identical-sequence group counted: the export would add a zero row for one (#575 review)
    (lambda m: set_var(m, 'mirna', 'counted_in', ['all' if n == 'miR-9003a-3p' else c for n, c in m.mod['mirna'].var['counted_in'].items()]),
     'matures that share a sequence must have exactly one counted member'),
    (lambda m: set_var(m, 'mirna', 'hairpin_accessions', [''] * m.mod['mirna'].n_vars), "must list as many items"),
    (lambda m: set_var(m, 'mirna', 'hairpin_accessions', ['' if ',' not in h else a for h, a in  # one-hairpin rows without MI
                                                          zip(m.mod['mirna'].var['mirbase_hairpins'], m.mod['mirna'].var['hairpin_accessions'])]),
     "must list as many items"),
    (lambda m: set_var(m, 'mirna', 'mirbase_accession', ['MI0000001' if k == 'mature' else '' for k in m.mod['mirna'].var['kind']]),
     "var['mirbase_accession'] must be MIMAT"),
    (lambda m: set_var(m, 'mirna', 'mirbase_name', ['mmu-x'] * m.mod['mirna'].n_vars), 'an arm feature has a miRBase mature name'),
    # the reference's own ID (#575 review): every mature has it, no arm has it, and from miRBase it is the MIMAT accession
    (lambda m: set_var(m, 'mirna', 'accession', ['MIMAT9999999'] * m.mod['mirna'].n_vars), 'an arm feature has an accession'),
    (lambda m: set_var(m, 'mirna', 'accession', ['MIMAT9999999' if k == 'mature' else '' for k in m.mod['mirna'].var['kind']]),
     'its miRBase accession equal to its accession'),
    (lambda m: set_var(m, 'mirna', 'mirbase_name', [''] * m.mod['mirna'].n_vars), 'every mature has its miRBase name'),
    (lambda m: set_obs(m, [m], 'External_ID', 'x'), 'differs from the shared obs'),
    (lambda m: m.uns['reference'].pop('mirna_release'), "uns['reference'] must record"),
    (lambda m: m.uns.pop('route'), "uns lacks 'route'"),
    (lambda m: m.uns.pop('placement_window'), "uns['placement_window'] must record max_offset, max_added, max_substitutions"),
    (lambda m: m.uns['placement_window'].pop('max_added'), "uns['placement_window'] must record"),
    (lambda m: m.uns['placement_window'].__setitem__('max_offset', 2.5), "uns['placement_window'] must record"),
    # a Boolean converts to 1, infinity overflows int(): both are malformed limits, not a traceback (#580 review)
    (lambda m: m.uns['placement_window'].__setitem__('max_substitutions', True), "uns['placement_window'] must record"),
    (lambda m: m.uns['placement_window'].__setitem__('max_substitutions', float('inf')), "uns['placement_window'] must record"),
    (lambda m: m.uns['placement_window'].__setitem__('max_offset', -1), "uns['placement_window'] must record"),
    # a fractional offset is not truncated into the window (#580 review)
    (lambda m: set_var(m, 'isomir', 'iso_3p', m.mod['isomir'].var['iso_3p'].astype('Float64').mask(m.mod['isomir'].var['iso_3p'] != 0, 3.5)),
     'the variant fields iso_5p, iso_3p, iso_add3p, iso_snv must be signed integers'),
    # an unsigned offset of 2^64 - 1 does not wrap to -1 and pass (#580 review)
    (lambda m: set_var(m, 'isomir', 'iso_5p', m.mod['isomir'].var['iso_5p'].astype('Float64').mask(m.mod['isomir'].var['iso_5p'] < 0, 0)
                       .astype('UInt64').mask(m.mod['isomir'].var['iso_3p'] != 0, 2**64 - 1)),
     'the variant fields iso_5p, iso_3p, iso_add3p, iso_snv must be signed integers'),
    # the fixture has a read trimmed at the 5' end and tailed reads: a narrower window than they were placed in
    (lambda m: m.uns['placement_window'].__setitem__('max_offset', 0), "a placed row lies outside uns['placement_window']"),
    (lambda m: m.uns['placement_window'].__setitem__('max_added', 0), "a placed row lies outside uns['placement_window']"),
    (lambda m: set_all_obs(m, 'donor', ['d1', '']), "obs['donor'] is reserved"),
    (lambda m: set_x(m, 'mirna', np.nan), 'mirna: X must be finite and non-negative'),
    (lambda m: set_x(m, 'isomir', -1.0), 'isomir: X must be finite and non-negative'),
    (lambda m: setattr(m.mod['mirna'], 'var_names', [m.mod['mirna'].var_names[0]] * 2 + list(m.mod['mirna'].var_names[2:])),
     'mirna: var_names must be unique'),
    (first_row_as_second, '(read, mirna) must be unique'),
    (lambda m: setattr(m.mod['mirna'], 'var', m.mod['mirna'].var.drop(columns='arm')), "mirna: var lacks ['arm']"),
    (lambda m: set_all_obs(m, 'Sample_Group', [None, 'x']), "obs['Sample_Group'] must hold the sample sheet as written"),
    (lambda m: set_all_obs(m, 'Sample_Group', [10, 2]), "obs['Sample_Group'] must hold the sample sheet as written"),
    (lambda m: set_var(m, 'mirna', 'kind', ['hairpin'] + list(m.mod['mirna'].var['kind'][1:])), "var['kind'] must be mature or arm"),
    (lambda m: set_var(m, 'isomir', 'placement', ['maybe'] + list(m.mod['isomir'].var['placement'][1:])), "var['placement'] must be"),
    (lambda m: set_var(m, 'isomir', 'iso_add3p_nt', m.mod['isomir'].var['iso_add3p_nt'].mask(
        (m.mod['isomir'].var['placement'] == 'placed').cumsum().eq(1) & (m.mod['isomir'].var['placement'] == 'placed'), 'ACGTA')),
     'iso_add3p or iso_snv disagree with their details'),
    (lambda m: set_var(m, 'isomir', 'weight', [1.5] + list(m.mod['isomir'].var['weight'][1:])), "var['weight'] must be in (0, 1]"),
    # the classes, the ncRNA features and the tRNA fragments (#555)
    (lambda m: set_x(m, 'classes', 1.0), "classes: the miRNA class must equal the sum of mod['isomir'].X"),
    (lambda m: set_all_obs(m, 'libsize_input', [100.0, 200.0]), "obs['libsize_input'] must hold the sample sheet as written"),
    (lambda m: set_var(m, 'classes', 'part', ['x'] + list(m.mod['classes'].var['part'][1:])), 'classes: var_names must be'),
    (lambda m: set_var(m, 'ncrna', 'compartment', ['cytosol'] + list(m.mod['ncrna'].var['compartment'][1:])), "var['compartment'] must be"),
    (lambda m: set_var(m, 'ncrna', 'gene_id', ['ENSMUSG00000000001'] + list(m.mod['ncrna'].var['gene_id'][1:])), 'ncrna: var_names must be'),
    (lambda m: set_x(m, 'ncrna', 99.0), "the features' counts must add up to their class and compartment"),
    (lambda m: set_var(m, 'ncrna', 'class', ['lncRNA'] + list(m.mod['ncrna'].var['class'][1:])), "features of class and compartment that mod['classes'] lacks"),
    (lambda m: set_x(m, 'trf', 0.5), "every tRNA feature's fragments must add up to its count"),
    # a tRNA feature without fragment rows, and no fragment rows at all, are not complete (#635 review)
    (lambda m: m.mod.__setitem__('trf', m.mod['trf'][:, m.mod['trf'].var['ncrna'] != 'tRNA|tRNA-Gly-GCC-2-1'].copy()),
     "every tRNA feature's fragments must add up to its count"),
    (lambda m: m.mod.__setitem__('trf', m.mod['trf'][:, []].copy()), "every tRNA feature's fragments must add up to its count"),
    (lambda m: set_var(m, 'trf', 'ncrna', [m.mod['ncrna'].var_names[m.mod['ncrna'].var['class'] == 'snoRNA'][0]] + list(m.mod['trf'].var['ncrna'][1:])),
     "var['ncrna'] must be tRNA features"),
    (lambda m: m.mod['trf'].layers.pop('absolute'), "layers['absolute'] must be sparse float64"),
    (lambda m: m.mod['trf'].layers.__setitem__('absolute', m.mod['trf'].X * 0.5), "layers['absolute'] must be finite and at least X"),
    (lambda m: set_var(m, 'trf', 'ncrna', ['tRNA|x'] + list(m.mod['trf'].var['ncrna'][1:])), "var['ncrna'] not in the ncrna features"),
    (lambda m: setattr(m.mod['ncrna'], 'X', np.asarray(m.mod['ncrna'].X.todense())), 'ncrna: X must be sparse'),
    (lambda m: set_var(m, 'classes', 'class', ['microRNA'] + list(m.mod['classes'].var['class'][1:])), 'the miRNA class must equal'),
    (lambda m: setattr(m.mod['ncrna'], 'var', m.mod['ncrna'].var.drop(columns='name')), "ncrna: var lacks ['name']"),
])
def test_each_validator_rule_fails(fresh, change, message):
    assert message in errors_after(fresh, change)


def test_a_normalized_layer_beside_the_rule_layers_is_valid(fresh):
    fresh.mod['mirna'].layers['vsd'] = np.log2(np.asarray(fresh.mod['mirna'].layers['templated_tails']) + 1)
    assert smallrna_mudata.check(fresh) == []


def test_modality_order_and_a_mature_without_sequence_fail(fresh):
    reordered = mudata.MuData({'isomir': fresh.mod['isomir'], 'mirna': fresh.mod['mirna']})
    assert smallrna_mudata.check(reordered) == ["modalities must be mirna, isomir, classes, ncrna, then those of trf, spikein, lengths present, "
                                                "in that order; got ['isomir', 'mirna']"]
    for order in (('mirna', 'isomir', 'classes', 'trf', 'ncrna'), ('mirna', 'isomir', 'classes', 'ncrna', 'spikein', 'trf')):
        assert smallrna_mudata.check(mudata.MuData({n: fresh.mod[n] for n in order}))[0].startswith('modalities must be')
    var = fresh.mod['mirna'].var
    set_var(fresh, 'mirna', 'sequence', np.where(var.index == var.index[var['kind'] == 'mature'][0], '', var['sequence']))
    assert 'a mature feature without sequence or accession' in ' | '.join(smallrna_mudata.check(fresh))
