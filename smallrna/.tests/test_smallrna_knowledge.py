"""Joining a knowledge-resource collection to a route's object (#582, smallrna/docs/knowledge-resources.md): members as
the features that carry their counts, one row per pair, conflicting weights left out, coverage for every set, on the
synthetic UNITAS object written to .h5mu and on MirGeneDB-shaped features. Needs mudata; skipped without it."""
import subprocess
import sys

import pytest

mudata = pytest.importorskip('mudata')
import pandas as pd  # noqa: E402

from test_smallrna_mudata import build_object, inputs  # noqa: E402
from unitas_fixture import SCRIPTS  # noqa: E402

sys.path.insert(0, str(SCRIPTS))
import smallrna_knowledge  # noqa: E402

SCRIPT = SCRIPTS / 'smallrna_knowledge.py'
# The synthetic UNITAS object: miR-9003a-3p (MIMAT9000005) has miR-9003b-3p's (MIMAT9000006) sequence, and UNITAS counts
# both under miR-9003b-3p (counted_in none and all); let-7z-5p is MIMAT9000001; arm features have no accession.
SETS = [('tf', 'TF1', 'MIMAT9000001', '1'), ('tf', 'TF1', 'MIMAT9000005', '1'), ('tf', 'TF1', 'MIMAT9000006', '1'),
        ('tf', 'TF2', 'MIMAT0000099', '1'),
        ('tf_signed', 'TF1', 'MIMAT9000001', '-1'), ('tf_signed', 'TF1', 'MIMAT9000005', '1'), ('tf_signed', 'TF1', 'MIMAT9000006', '-1')]


def write_sets(path, rows=SETS):
    path.write_text('\n'.join('\t'.join(r) for r in [('collection', 'source', 'target', 'weight')] + list(rows)) + '\n')
    return path


@pytest.fixture(scope='module')
def written(tmp_path_factory):
    """The synthetic UNITAS object, written and read back as a file (text columns become categoricals)."""
    base = tmp_path_factory.mktemp('knowledge')
    build_object(inputs(base)).write(base / 'unitas.h5mu')
    return base / 'unitas.h5mu'


def var(rows):
    """mod['mirna'].var of hand-made features: (name, kind, mirbase_accession, sequence, same_sequence, counted_in)."""
    frame = pd.DataFrame(rows, columns=['name'] + smallrna_knowledge.VAR_COLUMNS).set_index('name')
    frame.index.name = None
    return frame


def test_members_are_the_features_that_carry_their_counts(written):
    sets = smallrna_knowledge.read_sets(write_sets(written.parent / 'sets.tsv'), 'tf')
    net, coverage = smallrna_knowledge.join(sets, smallrna_knowledge.read_var(str(written)))
    # MIMAT9000005 and MIMAT9000006 are one sequence, counted under miR-9003b-3p: one member
    assert net.to_dict('records') == [{'source': 'TF1', 'target': 'let-7z-5p', 'weight': 1.0},
                                      {'source': 'TF1', 'target': 'miR-9003b-3p', 'weight': 1.0}]
    # every set of the collection has a coverage row, also one with no member in the object
    assert coverage.to_dict('records') == [
        {'collection': 'tf', 'source': 'TF1', 'members': 3, 'in_object': 3, 'features': 2, 'conflicts': 0},
        {'collection': 'tf', 'source': 'TF2', 'members': 1, 'in_object': 0, 'features': 0, 'conflicts': 0}]


def test_a_feature_given_two_weights_leaves_the_set(written):
    sets = smallrna_knowledge.read_sets(write_sets(written.parent / 'sets.tsv'), 'tf_signed')
    net, coverage = smallrna_knowledge.join(sets, smallrna_knowledge.read_var(str(written)))
    assert net.to_dict('records') == [{'source': 'TF1', 'target': 'let-7z-5p', 'weight': -1.0}]
    assert coverage[['features', 'conflicts']].values.tolist() == [[1, 1]]


def test_the_result_is_decoupler_network_and_limma_index_lists(written):
    """decoupler's network: str source and target, float weight, each pair once; split by source, limma's index lists."""
    sets = smallrna_knowledge.read_sets(write_sets(written.parent / 'sets.tsv'), 'tf')
    net, _ = smallrna_knowledge.join(sets, smallrna_knowledge.read_var(str(written)))
    assert list(net.columns) == ['source', 'target', 'weight']
    assert pd.api.types.is_string_dtype(net['source']) and pd.api.types.is_string_dtype(net['target']) and net['weight'].dtype == float
    assert not net.duplicated(['source', 'target']).any()
    features = set(mudata.read_h5ad(str(written), mod='mirna').var_names)
    index = {source: group['target'].tolist() for source, group in net.groupby('source')}
    assert index == {'TF1': ['let-7z-5p', 'miR-9003b-3p']} and set(index['TF1']) <= features


def test_cli_writes_the_network_and_the_coverage(written, tmp_path):
    result = subprocess.run([sys.executable, str(SCRIPT), 'join', '--sets', str(write_sets(tmp_path / 'sets.tsv')), '--collection', 'tf_signed',
                             '--object', str(written), '--output', str(tmp_path / 'net.tsv'), '--coverage', str(tmp_path / 'coverage.tsv')],
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert (tmp_path / 'net.tsv').read_text() == 'source\ttarget\tweight\nTF1\tlet-7z-5p\t-1\n'
    assert (tmp_path / 'coverage.tsv').read_text().splitlines() == [
        'collection\tsource\tmembers\tin_object\tfeatures\tconflicts', 'tf_signed\tTF1\t3\t3\t1\t1']


def test_cli_stops_on_an_unknown_collection_or_a_weight_that_is_no_number(written, tmp_path):
    for rows, collection, message in [(SETS, 'kegg', "no collection 'kegg' (it has tf, tf_signed)"),
                                      ([('tf', 'TF1', 'MIMAT9000001', 'up')], 'tf', 'a weight of tf is not a number')]:
        result = subprocess.run([sys.executable, str(SCRIPT), 'join', '--sets', str(write_sets(tmp_path / 'sets.tsv', rows)), '--collection', collection,
                                 '--object', str(written), '--output', str(tmp_path / 'net.tsv'), '--coverage', str(tmp_path / 'c.tsv')],
                                capture_output=True, text=True)
        assert result.returncode != 0 and message in result.stderr, result.stderr
        assert not (tmp_path / 'net.tsv').exists()


def test_a_mirgenedb_object_joins_on_the_accessions_it_has():
    """MirGeneDB features carry MIMAT accessions only where its GFF has a miRBase alias, and no hairpin columns are used."""
    features = var([('Hsa-Let-7-P1b_5p', 'mature', 'MIMAT0000062', 'TGAGGTAGTAGGTTGTATAGTT', '', 'all'),
                    ('Hsa-Mir-8-P1a_3p', 'mature', '', 'TAATACTGCCTGGTAATGATGA', '', 'all'),
                    ('Hsa-Mir-21_5p', 'mature', 'MIMAT0000076', 'TAGCTTATCAGACTGATGTTGA', '', 'all')])
    sets = pd.DataFrame([('tf', 'TF1', 'MIMAT0000062', 1.0), ('tf', 'TF1', 'MIMAT0000222', 1.0), ('tf', 'TF2', 'MIMAT0000076', 1.0)],
                        columns=smallrna_knowledge.SETS_COLUMNS)
    net, coverage = smallrna_knowledge.join(sets, features)
    assert net[['source', 'target']].values.tolist() == [['TF1', 'Hsa-Let-7-P1b_5p'], ['TF2', 'Hsa-Mir-21_5p']]
    assert coverage[['source', 'members', 'in_object', 'features']].values.tolist() == [['TF1', 2, 1, 1], ['TF2', 1, 1, 1]]


def test_a_member_is_carried_by_its_counted_twin_also_without_an_accession():
    """MirGeneDB (#583 review): a mature with a miRBase alias, counted under an identical mature that has none. The
    reads of the sequence are counted there, so that feature carries the member; it is never matched by itself."""
    sequence = 'TGAGGTAGTAGGTTGTATAGTT'
    features = var([('Hsa-Let-7-P1a_5p', 'mature', '', sequence, 'Hsa-Let-7-P1b_5p', 'all'),
                    ('Hsa-Let-7-P1b_5p', 'mature', 'MIMAT0000062', sequence, 'Hsa-Let-7-P1a_5p', 'none')])
    sets = pd.DataFrame([('c', 'S', 'MIMAT0000062', 1.0)], columns=smallrna_knowledge.SETS_COLUMNS)
    net, coverage = smallrna_knowledge.join(sets, features)
    assert net['target'].tolist() == ['Hsa-Let-7-P1a_5p'] and coverage[['in_object', 'features']].values.tolist() == [[1, 1]]


def test_arm_features_are_never_members():
    features = var([('miR-1-5p', 'mature', 'MIMAT0000001', 'ACGTACGTACGTACGTACGTAC', '', 'all'),
                    ('mir-1-3p', 'arm', 'MIMAT0000002', '', '', 'all_forms')])  # an arm with an accession is not a member either
    sets = pd.DataFrame([('c', 'S', 'MIMAT0000001', 1.0), ('c', 'S', 'MIMAT0000002', 1.0)], columns=smallrna_knowledge.SETS_COLUMNS)
    net, coverage = smallrna_knowledge.join(sets, features)
    assert net['target'].tolist() == ['miR-1-5p'] and coverage['in_object'].tolist() == [1]


def test_a_mature_counted_nowhere_without_a_counted_twin_stops_the_join():
    sequence = 'ACGTACGTACGTACGTACGTAC'
    sets = pd.DataFrame([('c', 'S', 'MIMAT0000001', 1.0)], columns=smallrna_knowledge.SETS_COLUMNS)
    for twin in [('miR-2', 'mature', 'MIMAT0000002', 'TTTTACGTACGTACGTACGTAC', 'miR-1', 'all'),   # another sequence
                 ('miR-2', 'mature', 'MIMAT0000002', sequence, 'miR-1', 'none')]:               # not counted either
        features = var([('miR-1', 'mature', 'MIMAT0000001', sequence, 'miR-2', 'none'), twin])
        with pytest.raises(smallrna_knowledge.JoinError, match='no counted mature of the same sequence stands for miR-1'):
            smallrna_knowledge.join(sets, features)


def test_one_collection_at_a_time_and_the_needed_columns():
    features = var([('miR-1', 'mature', 'MIMAT0000001', 'ACGT', '', 'all')])
    two = pd.DataFrame([('a', 'S', 'MIMAT0000001', 1.0), ('b', 'S', 'MIMAT0000001', 1.0)], columns=smallrna_knowledge.SETS_COLUMNS)
    with pytest.raises(smallrna_knowledge.JoinError, match='one collection is joined at a time'):
        smallrna_knowledge.join(two, features)
    with pytest.raises(smallrna_knowledge.JoinError, match=r"mod\['mirna'\].var has no counted_in"):
        smallrna_knowledge.join(two.iloc[:1], features.drop(columns='counted_in'))
