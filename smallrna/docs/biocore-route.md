# biocore 2.0 (`quant.method: biocore`)

biocore 2.0 counts every RNA class from one alignment per sample: miRNAs by mature, isomiRs, and the other classes of
the [class map](../rules/quant/rna_classes.tsv) by feature.
It aligns to the extended genome (the genome with the 45S rDNA unit and the mature tRNAs added, #585) and annotates
with the route's features (#620): Ensembl genes, miRBase arms placed on the genome, the added sequences.
A nuclear tRNA gene's feature also covers its leader (the 50 bases before it) and its trailer (from its 3' end to the
first run of four or more T within 50 bases, the Pol III terminator, else 50 bases), on its strand (#679). So their
reads (tRF-leader, tRF-1) count for the tRNA gene, as UNITAS counts its flank records for theirs.
A read that overlaps the gene only in a flank counts for it only when the gene's rows hold the whole read, so a read
that merely touches a flank keeps its own features (the feature table's `leader` and `trailer` columns tell the
assignment which rows are flanks).
Mitochondrial tRNA genes have no flanks: the mitochondrial genes abut.
The design and its evaluation are in #526.

The route writes count tables, its isomiRs as mirGFF3, the classes in the MuData writer's input format and the loci
behind every count in `quant/biocore/`, builds its MuData object (`biocore.h5mu`, [contract](anndata-contract.md))
and exports the delivered tables from it. With `quant.method: biocore` the delivery takes this route.

## Steps

| Rule | Per | Tool (image key) | Does |
| --- | --- | --- | --- |
| `biocore_collapse` | sample | [biocore_collapse.py](../rules/quant/scripts/biocore_collapse.py) (`default`) | Collapses the filtered reads; each sequence is named by itself, so it gets the same alignments in every sample |
| `biocore_align` | sample | Bowtie 2 (`smallrna_bowtie2`) | End to end, `-k 100 -L 16 -i S,1,0.50`, to the extended genome |
| `biocore_priority_reference` | project | [biocore_priority.py](../rules/quant/scripts/biocore_priority.py) (`default`) | The priority reference: the extended genome's added sequences, and the arms with 200 bases on each side (overlapping windows merged) |
| `biocore_priority_index` | project | Bowtie 2 (`smallrna_bowtie2`) | Indexes it |
| `biocore_priority_align` | sample | Bowtie 2 (`smallrna_bowtie2`) | The same settings but every alignment (`-a`, the reference being small), to the priority reference |
| `biocore_featurecounts` | sample | featureCounts (`smallrna_subread`) | `-F SAF -s 1 -O -M -Q 0 -T 1 -R SAM`: every alignment with the features it overlaps, for both alignments |
| `biocore_assign` | sample | [biocore_assign.py](../rules/quant/scripts/biocore_assign.py) (`default`) | Assigns each sequence once (below) |
| `biocore_competitors` | sample | [biocore_competitors.py](../rules/quant/scripts/biocore_competitors.py) (`default`) | Opt-in: the structured features a miRNA-compatible read's alignments also carry, apart from the assignment ([below](#competing-origin-evidence)) |
| `biocore_tables` | project | [biocore_tables.py](../rules/quant/scripts/biocore_tables.py) (`default`) | Shares reads with several candidates; writes the tables, the classes in the writer's format and the loci table |
| `biocore_lengths` | project | [biocore_lengths.py](../rules/quant/scripts/biocore_lengths.py) (`default`) | The reads of each class row and misc ncRNA family by read length, with the same shares, for the object's `lengths` modality (#666) |
| `biocore_mirgff3` | project | [biocore_mirgff3.py](../rules/quant/scripts/biocore_mirgff3.py) (`default`) | The miRNA reads, with the same shares, placed on their matures' miRBase hairpins ([mirgff3.py](../rules/quant/scripts/mirgff3.py), as for UNITAS); the miRNA features |
| `biocore_mudata` | project | [smallrna_mudata.py](../rules/quant/scripts/smallrna_mudata.py) `build` (`scanpy`) | The route's MuData object from the mirGFF3, the features, the classes, the loci, the lengths and the sample sheet (with spike-in sets, the filter's spike-in counts) |
| `biocore_export` | project | [smallrna_mudata.py](../rules/quant/scripts/smallrna_mudata.py) `export` (`scanpy`) | The delivered tables exported from the object, and a report log per sample from the object and the sample's trim report |
| `biocore_competitor_summary` | project | [biocore_competitors.py](../rules/quant/scripts/biocore_competitors.py) (`default`) | Opt-in: those reads per mature, sample and layer, with the mirGFF3's shares |

The reads are the filtered reads every step reads.
The extended genome has no spike-in sequences, so with spike-in sets listed the spike-in filter counts the spike-in
reads and removes them before the route; their counts are the filter's, the object's `spikein` modality with a
`spike-in` class row (`exprs/spikein_counts.tsv`, #574). That holds with either `filter.spikein.quantifier`: `native`
only makes UNITAS count spike-ins itself.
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


1. **Usable records.** These are the best-scoring alignments without indels or clipping that are templated (no
   mismatch) or have tails (at most 2 mismatches, all in the read's last 3 bases).
   If none is, the tRNA rule applies: a best-scoring record on a tRNA feature with at most 1 mismatch, after setting
   aside those in the last 3 bases of a read ending in CCA.
   On a nuclear tRNA gene the record must lie on the gene itself: modified bases are the mature tRNA's, so a mismatch
   in a leader or trailer is a sequencing error (#679).
   The read's form (`templated`, `tails`, `trna`) is the test it passed.
   When none of the best-scoring records passes, the read's best-scoring tail records whose read fits a miRBase arm's
   mature (step 2's fit, the tail set aside) are its usable records (#678). So a miRNA read with a non-templated tail
   keeps its arm when its best record lies elsewhere with a mismatch outside the tail. A record that only touches an
   arm, or overlaps it with its tail alone, takes no part.
   Only arms take part: non-templated 3' additions are a miRNA feature, and for other reads a mismatch outside the
   tail is more often a sequencing error at the read's own locus.
   A read whose best records pass a test is judged on them alone: a genome-templated record still outranks a tail
   record.
2. **miRNA first.** A read with a usable record on a miRBase arm is a miRNA read, and nothing else. Its candidates
   are the arms' mature accessions, narrowed to the matures the read fits (#677).
   A read fits a mature when it starts, and its templated part ends, within 3 bases of the mature's ends at one of
   the arm's loci: the window of the isomiR layers. Non-templated 3' bases are not part of the 3' offset.
   The matures with the smallest sum of the two offsets remain, all of them on a tie.
   The choice spans all the read's usable records, so it picks between loci as well as between the arms one record
   overlaps.
   When the read fits no mature, every arm it overlaps remains.
   So a mature whose sequence lies inside another's at another locus (miR-550b-3p in miR-550a-3p), or a mature whose
   reads also overlap a tandem copy's other arm (miR-941-3p), keeps its own reads: the split below would give them to
   the mature with reads of its own, and on that other arm they lie outside the window and leave the default count.
   A read that fits one mature and lies outside another's window goes to the one it fits.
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

## Competing-origin evidence

`biocore_competitors` records which structured features a read's alignments carry besides a miRNA arm or an Ensembl
miRNA gene (#693).
It reads the alignments as the assignment does, the priority records joined, but before steps 2 to 5 and apart from
their outcome: it changes no count, and a read's evidence is the same whatever it was assigned to (miRNA, `hairpin` or
another class).

- The records it reads are the read's usable records (step 1) and its other records without indels or clipping that
  are templated, have tails, or pass the tRNA rule. A record that passes only the tRNA rule has its tRNA features alone
  as competitors, though its arm or miRNA gene counts for the scope and the locus.
- A read is in scope when one of these records carries an arm or a miRNA gene: reads that fit their mature, those in
  the default `templated_tails` layer included, not only reads beyond the window.
- Its competitors are the tRNA, rRNA, snoRNA, snRNA and misc ncRNA features on those records; host classes (mRNA,
  lncRNA) and miRNA features are not.
- Each competitor says:
  - whether it lies at the same locus as an arm or miRNA gene (a hairpin inside a snoRNA) or elsewhere;
  - whether it is on an added sequence or the genome;
  - whether it holds the whole read or overlaps it;
  - for a nuclear tRNA gene, whether it lies on the gene's body or only its leader or trailer;
  - whether its record is in the usable set (its match is then the read's form) or, if not, which rule it passed.

These describe compatibility, not origin. A read with a competitor is not thereby misassigned.
A read without one has none reported, which does not make its origin unique: Bowtie 2 reports at most 100 genome
alignments, and not necessarily all of them below that.
The evidence holds the features on the reported alignments. The priority alignment reports every alignment to an added
sequence and every one that carries an arm, with the features there. Other genomic alignments can be missing, also one
that overlaps an arm's alignment without carrying the arm.
Whether the genome alignment reached the cap (`records` in `assigned.tsv.gz`) is a property of its own, independent of
the competitors.

`competitors.tsv` sums the evidence per mature, sample and layer with the mirGFF3's shares. For each it gives the
mature's reads, and those of them:
- with a competitor in the usable set;
- with one on an added sequence;
- with one in the genome at the same locus;
- with one in the genome at another locus;
- with competitors only outside the usable set;
- whose genome alignment reached the cap.

It also lists the usable competitors' classes. A read counts once in a column whatever its number of competitors.
Neither file is part of the MuData object or the report.
Most in-scope reads with a competitor have one competing feature; reads of multi-copy families (U2 snRNA loci, tRNA
families) have dozens, a row each.
The per-sample table is small beside `assigned.tsv.gz`. In a prototype of the same extraction the step took up to about
twice as long as the assignment.
Both are opt-in: neither `biocore_all` nor `quant_all` requests them; the target `biocore_competitors_all` does.
The evidence reads the annotated alignments, which are temporary. With them kept (`--notemp`), the target runs the two
rules alone. Without them, on a project made earlier, it remakes them: it filters, aligns and assigns the samples again
and rewrites the tables and the mirGFF3, so the project's next full run remakes the rest of the route too.

## Outputs in `quant/biocore/`

| File | Content |
| --- | --- |
| `mir_counts.tsv` | Reads per mature miRNA (miRBase name; `<name>_<accession>` where a name has several accessions, as for UNITAS), samples as columns |
| `isomir_counts.tsv` | Reads per mature miRNA and read sequence, with the read's form |
| `class_counts.tsv` | Reads per class of the class map, then `no feature`, `unusable` and `unaligned`; each sample's column sums to the reads the route read |
| `biocore.mirgff3.gff` | The miRNA reads as mirGFF3: one line per read and mature, with its shares (`weight`), placement and variant fields; `route_name` is the mature accession |
| `biocore_mirna_features.tsv` | Every mature of the route's features, with the miRBase hairpins that hold its sequence and their accessions, arm and matures of the same sequence (the `mirna` modality's features) |
| `reference.tsv` | The miRNA reference: database, release, checksums of the release's mature and hairpin files |
| `isomir_loci.tsv`, `biocore_hairpins.tsv` | Where the mirGFF3's reads lie, and the hairpins they are placed on: inputs of the object |
| `ncrna/lengths.tsv` | The reads of each class row and misc ncRNA family by read length (the object's `lengths` modality) |
| `biocore.h5mu` | The route's MuData object ([contract](anndata-contract.md)) |
| `export/` | The tables exported from the object (`mir_counts.tsv`, `mir_features.tsv`, the isomiR, loci, class, ncRNA and misc ncRNA family tables, `spikein_counts.tsv` with spike-in sets) and `multiqc/<sample>.smallrna.json`, the report logs; delivery links them (relative symlinks) |
| `ncrna/features.tsv`, `ncrna/counts.tsv`, `ncrna/totals.tsv` | The classes in the MuData writer's input format (#555): features `<class>\|<gene ID or name>` with their compartment, reads per feature and sample, and per sample the reads per class and compartment, with `no feature`, `unusable` and `unaligned` as parts of `no annotation` |
| `loci.tsv.gz` | The loci behind each sequence's candidates (reference, start, end, strand; an added sequence's own coordinates) and, for a miRNA candidate, the arms that remain at each locus, once per sequence |
| `competitors.tsv` | The competing-origin evidence per mature, sample and layer ([above](#competing-origin-evidence); opt-in, `biocore_competitors_all`) |
| `settings.tsv` | The settings that decide the counts, bound to `mir_counts.tsv` (#417) |
| `<sample>/collapsed.tsv` | Each sequence and its reads |
| `<sample>/assigned.tsv.gz` | Each sequence's status, form, number of genome alignments, candidates with their classes, a miRNA read's arms, and the records the priority alignment added |
| `<sample>/competitors.tsv.gz` | Opt-in, as `competitors.tsv`. Each in-scope sequence's competing features, one row per feature and record: feature, class, source (`added`, `genomic`), locus (`same`, `distinct`), contained, tRNA part (`body`, `flank`), rule (`usable`, else `exact`, `tails`, `trna`) and the record's span |
| `priority/` | The priority reference (`priority.fa`, `priority.saf`: every feature overlapping a window, in window coordinates) and its index |

The statuses: `unaligned` (no alignment), `unusable` (aligned, without a usable record), `no feature` (usable records,
none on a feature).
