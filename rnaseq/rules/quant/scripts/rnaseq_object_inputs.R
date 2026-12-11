#!/usr/bin/env Rscript
# The bulk RNA-seq object's inputs from Salmon (#605, rnaseq/docs/anndata-contract.md): tximport on every library's
# quant.sf without the Gibbs draws, at transcript level (txOut) and summarized to genes, written as six private tables
# for rnaseq_mudata.py build, at 17 significant digits so they read back to the same doubles:
#
#   Rscript rnaseq_object_inputs.R --samples L1 L2 ... --txinfo transcripts.tsv --outdir quant/salmon/object L1/quant.sf L2/quant.sf ...
#
# writes {tx,gene}_{counts,abundance,length}.tsv.gz (features as rows, libraries as columns) and importer.tsv (the
# tximport version and counts mode, as the object records them). A library is named by its quantification folder (the
# Sample_ID): the folders must be --samples, in that order, and the columns follow it. The header is the tables' first
# row, so a library may have any name. Stops when the libraries' targets differ (tximport's check), a target has no gene
# in --txinfo (summarizeToGene would drop it), or a value is not finite.
# Needs tximport, argparse and data.table (the `tximport` image).
suppressPackageStartupMessages({
    library(argparse)
    library(tximport)
    library(data.table)
})

parser <- ArgumentParser(description = "The bulk RNA-seq object's inputs from Salmon's quant.sf files")
parser$add_argument("quant", nargs = "+", help = "every library's quant.sf, in its quantification folder (the Sample_ID)")
parser$add_argument("--samples", nargs = "+", required = TRUE, help = "the workflow's samples, in its order: the folders' names")
parser$add_argument("--txinfo", required = TRUE, help = "gcfdb's transcript table, with transcript_id and gene_id")
parser$add_argument("--outdir", required = TRUE, help = "the folder for the six tables and importer.tsv")
args <- parser$parse_args()

# The gene order is tximport's (factor levels, then rowsum): collate as bytes, so it does not depend on the host's locale
invisible(Sys.setlocale("LC_COLLATE", "C"))

files <- args$quant
names(files) <- basename(dirname(files))
if (!identical(unname(names(files)), args$samples))
    stop("the quantification folders must be the workflow's samples in its order (", paste(args$samples, collapse = ", "),
         "), got ", paste(names(files), collapse = ", "))
if (anyDuplicated(names(files)))
    stop("two quant.sf files in folders of one name: ", paste(unique(names(files)[duplicated(names(files))]), collapse = ", "))

txinfo <- fread(args$txinfo, sep = "\t", colClasses = "character", na.strings = NULL, select = c("transcript_id", "gene_id"))
if (anyDuplicated(txinfo$transcript_id))
    stop(args$txinfo, ": transcripts listed twice: ", paste(head(unique(txinfo$transcript_id[duplicated(txinfo$transcript_id)]), 10), collapse = ", "))
if (any(txinfo$gene_id == ""))
    stop(args$txinfo, ": transcripts without a gene_id: ", paste(head(txinfo$transcript_id[txinfo$gene_id == ""], 10), collapse = ", "))

txi <- tryCatch(tximport(files, type = "salmon", txOut = TRUE, dropInfReps = TRUE),
                error = function(e) stop("tximport on the quant.sf files (a library whose targets differ from the first's stops it): ",
                                         conditionMessage(e), call. = FALSE))
missing <- setdiff(rownames(txi$counts), txinfo$transcript_id)
if (length(missing))
    stop(length(missing), " quantified targets have no gene in ", args$txinfo, ": ", paste(head(missing, 10), collapse = ", "))
gene <- summarizeToGene(txi, as.data.frame(txinfo))

write_table <- function(m, id, name) {
    if (!is.double(m) || any(!is.finite(m)))
        stop(name, ": values must be finite doubles")
    # the header as the first row of text columns, so a library named like the ID column cannot replace it
    out <- data.table(c(id, rownames(m)))
    for (j in seq_len(ncol(m)))
        set(out, j = paste0("V", j + 1), value = c(colnames(m)[j], sprintf("%.17g", m[, j])))
    fwrite(out, file.path(args$outdir, name), sep = "\t", quote = FALSE, col.names = FALSE, compress = "gzip")
}
dir.create(args$outdir, showWarnings = FALSE, recursive = TRUE)
write_table(txi$counts, "transcript_id", "tx_counts.tsv.gz")
write_table(txi$abundance, "transcript_id", "tx_abundance.tsv.gz")
write_table(txi$length, "transcript_id", "tx_length.tsv.gz")
write_table(gene$counts, "gene_id", "gene_counts.tsv.gz")
write_table(gene$abundance, "gene_id", "gene_abundance.tsv.gz")
write_table(gene$length, "gene_id", "gene_length.tsv.gz")
fwrite(data.table(field = c("importer", "importer_version", "counts_from_abundance", "gene_counts_from_abundance"),
                  value = c("tximport", as.character(packageVersion("tximport")), txi$countsFromAbundance, gene$countsFromAbundance)),
       file.path(args$outdir, "importer.tsv"), sep = "\t", quote = FALSE)
