# UNITAS (`quant.method: unitas`)

**UNITAS** 1.8.0 (`gcfntnu/unitas:1.8.0-1`, patched to run offline and fail on errors), one of the two routes a project
can deliver, and the default; the other is [biocore 2.0](biocore-route.md).
Rules: [`rules/quant/unitas.smk`](../rules/quant/unitas.smk).

UNITAS reads the filtered reads and removes no adapters itself. There is no read deduplication: `filter.dedup: true`
stops the workflow at load. Each sample runs in its own work directory
([`run_unitas.sh`](../rules/quant/scripts/run_unitas.sh)).
UNITAS runs with `-species_miR_only`: it otherwise maps the reads left after the organism's miRNAs to other species'
miRNA hairpins before tRNA and the other classes, and many are tRNA 3′ fragments.
It also runs with `-skip_dust` ([counting limitations](#counting-limitations)).

The route's own tables are in `quant/unitas/`; the workflow builds the route's MuData object (`unitas.h5mu`,
[contract](anndata-contract.md)) from them and exports the delivered tables from it.

## Reference dumps

Its reference is described in [gcfdb](../../gcfdb/README.md#small-rna-quantifier-references).
Reference dumps exist for human and mouse (Ensembl 116) and rat (Ensembl 113, mRatBN7.2); another organism stops the
workflow at load.
Dumps that record their assembly (`gcf_manifest.tsv`) must be built from the genome's Ensembl release,
`db.ensembl.release`, or the run stops; older dumps are recorded as not checked
([`unitas_reference.py`](../rules/quant/scripts/unitas_reference.py)).

With `db.unitas.mirna_db: mirgenedb` miRNAs are annotated against MirGeneDB 3.0 and named by gene and arm
(`Let-7-P1b-5p`), so tables are not comparable by name with miRBase runs.

Ensembl ncRNA targets are named `<class>|<symbol>-<gene>` (`lncRNA|A1BG-AS1-ENSG00000268895.6`), a gene's further
transcripts with `_(n)` appended, and transcripts without a gene symbol `<class>|<transcript>-<gene>`; dumps before
`20-11-2026` kept a `>` in the latter and wrote `<symbol>-(n)`.
The `05-12-2026` dumps name cDNA targets `<class>|<symbol>-<gene>`, or `<class>|<gene>` for a gene without a symbol
(`IG_V_gene|ENSG00000278263.2`).

The default release's dumps (`db.unitas.release`, below):

- keep only the primary assembly's genes (no alternative-haplotype or patch copies).
- add the 45S pre-rRNA (reads from the 5.8S long form, 28S 5′-end variants and spacers) and mask snoRNA copies
  inside host-gene transcripts, as UNITAS divides a read equally over every matching record.
- build the tRF-1 and tRNA-leader records from the dump's own sources, so rat's name their tRNA: nuclear ones from
  its GtRNAdb tRNAs and genome, mitochondrial ones from Ensembl's Mt_tRNA records in its ncRNA file and the
  mitochondrial sequence, named as UNITAS names those records without the gene ID (`tRNA-leader_AY172581.13`).

Y RNA counts as misc ncRNA, family `Y_RNA` in `misc_rna_families.tsv`, in all three species and both routes: Ensembl
  files human RNY5 as a `lncRNA` transcript (gene `ENSG00000286171`), a second mouse Rny1 gene (`ENSMUSG00000138036`)
as `lncRNA`, and rat's Y RNA genes under a class of their own (`Y_RNA`); the class map the routes share
([`rna_classes.py`](../rules/quant/scripts/rna_classes.py)) places them in misc ncRNA.

## Settings

| Key | Default | Effect |
| --- | --- | --- |
| `db.unitas.release`, `db.unitas.mirna_db`, `db.unitas.mirgenedb_release` | `05-12-2026`, `mirbase`, `05-12-2026-mirgenedb` ([main.config](../../main.config)) | The dump and its miRNA database |
| `db.mirbase.release` | `23.1` | With a miRBase dump, must equal the dump's miRBase release; a MirGeneDB dump is annotated from its own GFF, whose release must equal the dump's |
| `filter.spikein.quantifier` | `bowtie` | `native`: UNITAS estimates the spike-ins itself from the reads that include them ([spike-ins](../README.md#spike-in-counts)) |
| `filter.contaminants` | Off | `quantifier: unitas` adds the sequences to the UNITAS reference |

## Outputs in `quant/unitas/`

- UNITAS's own tables (`mir_counts.tsv`, `isomir_counts.tsv`) as the route's raw output. In the object, reads UNITAS names after a hairpin
  copy (`let-7a-1-5p`) are counted on the mature.
- `settings.tsv`: the settings that decide its counting, with its count table's SHA-256 (#417).
- `unitas.h5mu` and `export/`: the route's object and the tables exported from it, which delivery links
  ([contract](anndata-contract.md#unitas-implementation-and-status)).
- UNITAS's own HTML logs, delivered as `logs/unitas/<sample>`. The report does not run MultiQC's UNITAS module:
  `gcf_smallrna` draws the RNA classes and read lengths of either route from the object's report logs.
- `quant/unitas/adata.h5ad` (rule `unitas_mirna_anndata`, [`create_anndata.py`](../rules/quant/scripts/create_anndata.py))
  is legacy and not built by the delivery.

## Counting limitations

What UNITAS does that the delivered tables inherit, and where the workflow's own placement of the miRNA reads limits the effect (#561). None is fixed; UNITAS's own tables in `quant/unitas/` keep them in full.

- **miRNA is searched first, with up to three differences** (internal mismatches plus a tail), before tRNA and the other classes. A read that matches a tRNA exactly but a miRNA with one mismatch is a miRNA read in UNITAS's own summaries and the object's `miRNA` class. In the object it stays out of the default layer and `mir_counts.tsv` where its placement keeps the substitution or falls outside the placement window; a mismatch at the mature's last base places as a trimmed 3′ end plus a non-templated tail, without a substitution, and such a read counts in the default layer (#550).
- **No hierarchy among the other classes.** A read is divided evenly over every matching record of the ncRNA and cDNA references. lncRNA keeps every transcript as a record, so it takes shares of reads from small RNAs that overlap or resemble lncRNA transcripts (UNITAS's own summaries; #555). This is why the dumps mask snoRNA copies in host-gene transcripts. The object's `classes`, `ncrna` and `trf` modalities count these reads again by the class precedence biocore 2.0 shares ([`unitas_ncrna.py`](../rules/quant/scripts/unitas_ncrna.py), [contract](anndata-contract.md)), and the delivered tables are exported from it; UNITAS's own tables in `quant/unitas/` still show its split.
- **Precursor reads count as miRNA.** Reads from the hairpin loop, or reaching past the mature's ends, are counted on the miRNA. The object keeps those beyond the placement window outside it (`beyond_limits`, or `no_mature` on an arm feature): in `all_forms` and the `miRNA` class, not in the default layer. Within the window, a longer read is an isomiR of the mature (a templated extension, a non-templated tail) and counts in the default layer.
- **The arm is assigned by position** (the read's start plus half its length against half the hairpin's length). The object resolves the label to the mature on that arm by the same rule, so a mature whose name disagrees with its position still gets its reads. A read whose own position falls on the other half from its mature's (near the hairpin's middle) gets the other arm: it does not place on that arm's mature and is counted on the arm's feature outside the window (`beyond_limits` or `no_mature`; `all_forms` only).
- **N bases and reads extending past the hairpin end** hide substitutions from UNITAS's own tail and modification tables. The object places the reads itself: an N that stays a substitution in the read's placement keeps it out of the default layer, while an N among the last bases (the mature's last base included) can place as a non-templated tail, and such a read counts in the default layer. The mirtop copy leaves every read with N out.
- UNITAS runs with `-skip_dust` (#696), its documented option to disable DUST filtering before annotation. Repeat-rich reads reach the miRNA search and other annotation steps. Under it UNITAS writes no annotation-matrix row for a read without any hit; the object counts those reads as unannotated from UNITAS's `fasta/unitas.no-annotation.fas` (#724). Changing to this option reruns UNITAS and its downstream outputs; affected miRNA counts change.
- **The piRNA-cluster search has no read-length window:** short reads hit clusters by chance, and long reads that are not piRNAs are included.
- **Mitochondrial tRF-1 and leader records overlap neighbouring mitochondrial genes**, so UNITAS shares their reads with those genes; the object drops the tRF-1 or leader label of a read that also lies on a mitochondrial gene's body ([`unitas_ncrna.py`](../rules/quant/scripts/unitas_ncrna.py)).
- **Collapsed reads with equal counts are written in Perl's hash order**, which varies between runs; whether that changes any output was not tested.
