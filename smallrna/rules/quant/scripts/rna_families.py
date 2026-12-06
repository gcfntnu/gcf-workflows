"""misc ncRNA families (#379): the rule that files a misc ncRNA feature under Y RNA, 7SK, 7SL or other. One copy for the
export's misc_rna_families.tsv (smallrna_mudata.py) and the routes' read lengths by family (#666), so the two agree.

It lives outside rna_classes.py on purpose: that file's bytes name the routes' assignments (params.classes_id in
biocore.smk and unitas.smk), so any edit there reassigns every project's reads; an edit here does not.
"""

# misc ncRNA families (#379) by gene name, the first match counting (case ignored): (row, name prefixes). Ensembl names
# many of its Rfam-derived genes after the family (Y_RNA, 7SK, Metazoa_SRP).
FAMILIES = (('Y_RNA', ('RNY', 'Y_RNA')), ('7SK', ('RN7SK', '7SK')), ('7SL', ('RN7S', 'Metazoa_SRP')), ('other', ()))
FAMILY_NAMES = tuple(name for name, _ in FAMILIES)


def family(name, gene_id='', y_rna_genes=()):
    """The family of a misc ncRNA feature: Y RNA when its Ensembl gene (version dropped) is one of `y_rna_genes` (Y RNA
    genes that Ensembl files under another biotype or without a symbol, which the class map moves to misc ncRNA:
    rna_classes.Y_RNA_GENES), otherwise by its name's prefix, `other` without a match."""
    if (gene_id or '').split('.', 1)[0] in y_rna_genes:
        return FAMILY_NAMES[0]
    upper = (name or '').upper()
    return next((row for row, prefixes in FAMILIES if prefixes and upper.startswith(tuple(p.upper() for p in prefixes))),
                FAMILY_NAMES[-1])
