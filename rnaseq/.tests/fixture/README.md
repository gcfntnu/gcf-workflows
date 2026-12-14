# Synthetic Salmon fixture

A small synthetic bulk RNA-seq quantification for tests of the bulk object (#605). It is
made once by `make_fixture.py` (seeded) and `run_salmon.sh`; tests use the committed files and never rerun Salmon.

- **Transcriptome:** 70 transcripts in 36 genes (`SYNT*`, `SYNG*`), with transcript versions in the IDs.
  `transcripts.tsv` maps them to genes in the columns of a gcfdb transcript table, with `NA` and empty text in
  `transcript_support_level`.
- **Genes:** `genes.tsv`, gcfdb's gene table columns (`gene_id` unversioned, `gene_version`, `gene_name` with one empty,
  `gene_biotype`, `gc_content` as Python writes it, `length`), listed in reverse order, as a GTF's order is not the object's.
- **Sample sheet:** `sample_info.tsv`, the four libraries with their rows in another order (L2, L4, L1, L3) and text that must
  survive as written: `010`, `2.10` beside `2.1`, `NA`, empty values, and a column name with `/`. `Source` is an ordinary
  project column: L1 and L2 are two submitted items of one source (`SRC1`), which the object keeps as two rows. The file
  columns (`R1`, `R2`, `paired_end`) are not carried.
- **Libraries:** `salmon/L1` to `salmon/L4`, single-end reverse-stranded reads (40,000 to 80,000) quantified with Salmon
  1.7.0 and `salmon_map`'s arguments (`-l SR`, `--numGibbsSamples 100`). Each library keeps `quant.sf`, `cmd_info.json`,
  `aux_info/meta_info.json` and the 100 Gibbs draws in `aux_info/bootstrap/`, which tximport reads as inferential
  replicates. Salmon's target order is the same in every library.
- **tximport's gene values:** `tximport/gene_{counts,abundance,length}.tsv`, genes as rows and libraries as columns at
  17 significant digits, written once by tximport 1.42.0 (`gcfntnu/tximport:1.42.0-1`) from the four `quant.sf` files
  and `transcripts.tsv` (`tximport(files, type = "salmon", tx2gene = ...)`, countsFromAbundance `no`). The object's
  writer must give these values; `SYNG0001` to `SYNG0003` take each branch of the gene length rule.

## Cases

| Feature | Case | For |
|---|---|---|
| `SYNG0001` (`SYNT0001.1` 500 bp, `SYNT0002.1` 3,000 bp, shared exons) | isoform switch: simulated as 90% short molecules in L1 and L2 and 90% long in L3 and L4; Salmon's TPM gives the short isoform 90.7%, 90.3%, 10.8% and 7.2% of the gene in L1 to L4, and 50.5%, 49.3%, 1.3% and 0.8% of its reads | gene lengths that change between libraries (tximport offsets), ambiguous reads |
| `SYNG0002` (`SYNT0003.1`, `SYNT0004.1`) | zero in every library | gene length when abundance is zero everywhere |
| `SYNG0003` (`SYNT0005.1`) | zero in L4 only | gene length when abundance is zero in some libraries |
| `SYNG0004` (`SYNT0006.1`, 350 bp) | short, high TPM | TPM and counts ranking genes differently |
| `SYNG0005` (`SYNT0007.1`, 6,000 bp) | long, many reads | the same, the other way |
| `SYNG0006` (`SYNT0008.1` to `SYNT0010.1`) | three isoforms; `SYNT0010.1` never expressed | a zero transcript in an expressed gene |
| `SYNG0007` to `SYNG0036` | background genes of one to three isoforms | |
| L1, L2 | the same composition at different depth (a repeat library) | libraries kept apart, never merged |

## Used by

- `rnaseq/.tests/test_rnaseq_mudata.py` (#605): builds the bulk object from the `quant.sf` files and compares its genes
  with `tximport/`.

## Regenerating

`python3 make_fixture.py WORK/fixture && ./run_salmon.sh WORK` rewrites `salmon/`, `transcripts.tsv` and `genes.tsv`;
`sample_info.tsv` is written by hand. Gibbs
sampling is random, so the draws and estimates change: `tximport/` must then be written again from the new files, and
tests that use the fixture must pass again.
