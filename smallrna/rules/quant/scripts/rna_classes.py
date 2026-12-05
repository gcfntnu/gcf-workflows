"""RNA classes of small-RNA reads for every quantification route (#555, #526): the biotype map and two name rules.

rna_classes.tsv (next to this folder) gives each Ensembl biotype (and UNITAS's `tRNA`, the arms' `mature_miRNA` of the
extended features) its class and level: Ensembl's `miRNA` genes are the class `hairpin`, on the level of miRNA, and
`artifact` is `other`, last. A read annotated with features of several classes counts for the classes of the lowest
level, and classes on one level share it. The class names are those of smallrna/benchmark/classes.py, and the two must agree (test_rna_classes.py). A
biotype without a row stops the caller instead of falling into a class.

- Y RNA (#423): Ensembl files a few Y RNA genes under another biotype (human RNY5 and a mouse Rny1 gene as lncRNA;
  rat's Y RNA genes have the biotype Y_RNA), so `classify` moves them to `misc ncRNA`, where the other Y RNA genes are.
- Mitochondrial genes: the Ensembl gene name starts with `MT-` in any case (human MT-ND1, mouse mt-Tf, rat Mt-nd1).
  Rat's mitochondrial rRNA and tRNA genes have no such name; take their compartment from the biotypes Mt_rRNA and
  Mt_tRNA or the gene's chromosome.
"""
import csv
import functools
from pathlib import Path
import re
import types

TSV = Path(__file__).resolve().parents[1] / 'rna_classes.tsv'
COLUMNS = ['biotype', 'class', 'level']
Y_RNA_BIOTYPES = frozenset({'Y_RNA'})
Y_RNA_GENES = frozenset({'ENSG00000286171', 'ENSMUSG00000138036'})  # human RNY5; the mouse Rny1 gene with the biotype lncRNA
Y_RNA_CLASS = 'misc ncRNA'


@functools.lru_cache(maxsize=None)
def load(path=TSV):
    """{biotype: (class, level)} of a class table, read-only; a wrong header, a repeated biotype, a level that is not a
    positive integer or a class on two levels stops with the file and line."""
    path = Path(path)
    table, levels = {}, {}
    with open(path, newline='') as fh:
        reader = csv.reader(fh, delimiter='\t')
        header = next(reader, None)
        if header != COLUMNS:
            raise ValueError('{}: header must be {}, got {}'.format(path, '\t'.join(COLUMNS), header))
        for line, row in enumerate(reader, 2):
            if len(row) != len(COLUMNS) or not all(row):
                raise ValueError('{}:{}: expected {} non-empty fields, got {}'.format(path, line, len(COLUMNS), row))
            biotype, name, level = row
            if not re.fullmatch('[0-9]+', level) or int(level) < 1:
                raise ValueError('{}:{}: level {!r} is not a positive integer'.format(path, line, level))
            if biotype in table:
                raise ValueError('{}:{}: biotype {} twice'.format(path, line, biotype))
            if levels.setdefault(name, int(level)) != int(level):
                raise ValueError('{}:{}: class {} on levels {} and {}'.format(path, line, name, levels[name], level))
            table[biotype] = (name, int(level))
    return types.MappingProxyType(table)


def lookup(biotype, path=TSV):
    """(class, level) of a biotype; one without a row stops with a ValueError naming it."""
    try:
        return load(path)[biotype]
    except KeyError:
        raise ValueError('biotype {!r} has no row in {}'.format(biotype, path)) from None


def is_y_rna(biotype, gene_id):
    """Whether a feature is Y RNA that Ensembl files outside misc_RNA, from its biotype and its Ensembl gene ID
    (versioned or not); gene names and symbols are not read."""
    return biotype in Y_RNA_BIOTYPES or (gene_id or '').split('.', 1)[0] in Y_RNA_GENES


def classify(biotype, gene_id=None, path=TSV):
    """(class, level) of a feature: its biotype's row (which must exist), with Y RNA (is_y_rna) moved to misc ncRNA."""
    row = lookup(biotype, path)
    if is_y_rna(biotype, gene_id):
        return Y_RNA_CLASS, level(Y_RNA_CLASS, path)
    return row


def level(name, path=TSV):
    """The level of a class; a class without a row stops with a ValueError naming it."""
    for class_, class_level in load(path).values():
        if class_ == name:
            return class_level
    raise ValueError('class {!r} has no row in {}'.format(name, path))


def is_mitochondrial(name):
    """Whether an Ensembl gene name is a mitochondrial gene's (`MT-` in any case: MT-ND1, mt-Tf, Mt-nd1)."""
    return name[:3].upper() == 'MT-'
