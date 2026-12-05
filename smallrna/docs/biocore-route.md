# biocore 2.0 (`quant.method: biocore`)

biocore 2.0 counts every RNA class from one alignment per sample: miRNAs by mature, isomiRs, and the other classes of
the [class map](../rules/quant/rna_classes.tsv) by feature.
It aligns to the extended genome (the genome with the 45S rDNA unit and the mature tRNAs added, #585) and annotates
with the route's features (#620): Ensembl genes, miRBase arms placed on the genome, the added sequences.
The design and its evaluation are in #526.

Today the route writes count tables, its isomiRs as mirGFF3, the classes in the MuData writer's input format and the
loci behind every count in `quant/biocore/`.
The MuData object, delivery (#628) and the benchmark adapters follow in later parts of #526; until then a project's
delivery still comes from UNITAS.

## Steps

| Rule | Per | Tool (image key) | Does |
| --- | --- | --- | --- |
| `biocore_collapse` | sample | [biocore_collapse.py](../rules/quant/scripts/biocore_collapse.py) (`default`) | Collapses the filtered reads; each sequence is named by itself, so it gets the same alignments in every sample |
| `biocore_align` | sample | Bowtie 2 (`smallrna_bowtie2`) | End to end, `-k 100 -L 16 -i S,1,0.50`, to the extended genome |
| `biocore_priority_reference` | project | [biocore_priority.py](../rules/quant/scripts/biocore_priority.py) (`default`) | The priority reference: the extended genome's added sequences, and the arms with 200 bases on each side (overlapping windows merged) |
| `biocore_priority_index` | project | Bowtie 2 (`smallrna_bowtie2`) | Indexes it |
| `biocore_priority_align` | sample | Bowtie 2 (`smallrna_bowtie2`) | The same settings but every alignment (`-a`, the reference being small), to the priority reference |
| `biocore_spikein_index` | project | Bowtie 2 (`smallrna_bowtie2`) | With native spike-ins: indexes the project's spike-in sets (`filter/spikein/spikein.fa`) |
| `biocore_spikein_align` | sample | Bowtie 2 (`smallrna_bowtie2`) | With native spike-ins: the priority alignment's settings (every alignment), forward strand only (`--norc`), to the spike-ins |
| `biocore_featurecounts` | sample | featureCounts (`smallrna_subread`) | `-F SAF -s 1 -O -M -Q 0 -T 1 -R SAM`: every alignment with the features it overlaps, for both alignments |
| `biocore_assign` | sample | [biocore_assign.py](../rules/quant/scripts/biocore_assign.py) (`default`) | Assigns each sequence once (below) |
| `biocore_tables` | project | [biocore_tables.py](../rules/quant/scripts/biocore_tables.py) (`default`) | Shares reads with several candidates; writes the tables, the classes in the writer's format and the loci table |
| `biocore_mirgff3` | project | [biocore_mirgff3.py](../rules/quant/scripts/biocore_mirgff3.py) (`default`) | The miRNA reads, with the same shares, placed on their matures' miRBase hairpins ([mirgff3.py](../rules/quant/scripts/mirgff3.py), as for UNITAS); the miRNA features |

The reads are the filtered reads every step reads.
With `filter.spikein.quantifier: bowtie` the spike-ins are removed before the route; with `native` the route reads the
reads with the spike-ins still in and estimates them itself (spike-ins first, below).
The route does not quantify contaminants: `filter.contaminants.quantifier: unitas` stops it.

## Counting

Each sequence is assigned once, from its alignments.
Bowtie 2 reports at most 100 of a read's alignments, an arbitrary choice when it has more equally good ones, so a
repeat-derived read can lack its arm (e.g. the miR-548 family) or its added tRNA in the genome alignment.
The priority alignment, which reports every alignment, adds them: its records that carry an arm or lie on an added
sequence join the genome records, at their genome position and with every feature there (a host gene, a tRNA the arm
overlaps), unless the genome alignment has that alignment already.
Its other records take no part, so a read without an arm or added sequence is assigned from its genome alignment alone.
A read overlapping an arm fits its window when it is at most 200 bases longer than the overlap.


0. **Spike-ins first** (native spike-ins only). A read with a usable record (step 1's test) on a spike-in is a
   spike-in read, whatever its genome alignments. Its candidates are those spike-ins, class `spike-in`.
1. **Usable records.** These are the best-scoring alignments without indels or clipping that are templated (no
   mismatch) or have tails (at most 2 mismatches, all in the read's last 3 bases).
   If none is, the tRNA rule applies: a best-scoring record on a tRNA feature with at most 1 mismatch, after setting
   aside those in the last 3 bases of a read ending in CCA.
   The read's form (`templated`, `tails`, `trna`) is the test it passed.
2. **miRNA first.** A read with a usable record on a miRBase arm is a miRNA read, and nothing else. Its candidates
   are the arms' mature accessions.
3. **Added sequences win ties.** Among the other reads' usable records with a feature, records on the added 45S unit
   or mature tRNAs set the genomic ones aside.
4. **Precedence by majority-structured votes.** Each remaining record is a locus, and votes for its features' classes
   on the lowest level of the class map.
   Structured classes (levels above mRNA) outvote host classes. The class with most votes wins; ties go to the lower
   level, and then share.
   On the mitochondrial genome, where genes abut, a record counts only the features covering most of the read.
5. **Hairpin.** A read on an Ensembl miRNA gene but on no arm is class `hairpin`, apart from the miRNA total.

Reads with several candidates are shared in proportion to each candidate's reads from reads on it alone, summed over
all the project's samples (#554, as in the UNITAS route); equally when no candidate has such reads.
A candidate whose share is zero is in no output.
A miRNA read is divided by mature accession.

**isomiRs.** Each miRNA read is placed on its matures' miRBase hairpins and described against the mature, as the
UNITAS route's reads are ([MuData contract](anndata-contract.md), mirGFF3).
A read that overlaps an arm counts for miRNA wherever on the arm; one that starts or ends more than 3 bases from the
mature's ends is counted on it without variant fields (placement `beyond_limits`), so only in the `all_forms` layer,
not in the default `templated_tails`.
The form in `isomir_counts.tsv` (templated, tails, trna) is about mismatches to the genome; the layers are about the
read's position against the mature: a read longer than the mature at its 3' end on the genome is a templated form in
`isomir_counts.tsv` and an isomiR with `iso_3p` in the mirGFF3.
The mirGFF3 describes reads against the miRBase hairpins, and a few end at their mature or start just before it.
There a templated extension past the hairpin's end is written as a non-templated addition (`iso_add3p`), and a read
that starts before the hairpin is `beyond_limits`, located at its best fit on the hairpin.
A read of a mature with several hairpins is described against whichever fits it within the window, which need not
be the hairpin at its locus.
`loci.tsv.gz` has every read's place on the genome.
Matures of one sequence are features of their own, each with its share of the reads (#554); UNITAS counts them as one.

## Outputs in `quant/biocore/`

| File | Content |
| --- | --- |
| `mir_counts.tsv` | Reads per mature miRNA (miRBase name; `<name>_<accession>` where a name has several accessions, as for UNITAS), samples as columns |
| `isomir_counts.tsv` | Reads per mature miRNA and read sequence, with the read's form |
| `class_counts.tsv` | Reads per class of the class map, then `spike-in` (native spike-ins), `no feature`, `unusable` and `unaligned`; each sample's column sums to the reads the route read |
| `spikein_counts.tsv` | With native spike-ins: reads per spike-in, every spike-in of the project's sets, zeros included |
| `biocore.mirgff3.gff` | The miRNA reads as mirGFF3: one line per read and mature, with its shares (`weight`), placement and variant fields; `route_name` is the mature accession |
| `biocore_mirna_features.tsv` | Every mature of the route's features, with the miRBase hairpins that hold its sequence and their accessions, arm and matures of the same sequence (the `mirna` modality's features) |
| `reference.tsv` | The miRNA reference: database, release, checksums of the release's mature and hairpin files |
| `ncrna/features.tsv`, `ncrna/counts.tsv`, `ncrna/totals.tsv` | The classes in the MuData writer's input format (#555): features `<class>\|<gene ID or name>` with their compartment, reads per feature and sample, and per sample the reads per class and compartment, with `no feature`, `unusable` and `unaligned` as parts of `no annotation` |
| `loci.tsv.gz` | The loci behind each sequence's candidates (reference, start, end, strand; an added sequence's own coordinates), once per sequence |
| `settings.tsv` | The settings that decide the counts, bound to `mir_counts.tsv` (#417) |
| `<sample>/collapsed.tsv` | Each sequence and its reads |
| `<sample>/assigned.tsv.gz` | Each sequence's status, form, number of genome alignments, candidates with their classes, a miRNA read's arms, and the records the priority alignment added |
| `priority/` | The priority reference (`priority.fa`, `priority.saf`: every feature overlapping a window, in window coordinates) and its index |

The statuses: `unaligned` (no alignment), `unusable` (aligned, without a usable record), `no feature` (usable records,
none on a feature).
