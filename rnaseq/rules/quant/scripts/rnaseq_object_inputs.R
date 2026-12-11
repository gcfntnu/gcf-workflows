#!/usr/bin/env Rscript
# The bulk RNA-seq object's inputs from Salmon (#605, rnaseq/docs/anndata-contract.md): tximport on every library's
# quant.sf without the Gibbs draws, at transcript level (txOut) and summarized to genes, written as six tables for
# rnaseq_mudata.py build, at 17 significant digits so they read back to the same doubles:
#
#   Rscript rnaseq_object_inputs.R --samples L1 L2 ... --txinfo transcripts.tsv --outdir quant/salmon/object L1/quant.sf L2/quant.sf ...
#
# writes {tx,gene}_{counts,abundance,length}.tsv.gz (features as rows, libraries as columns). A library is named by its
# quantification folder (the Sample_ID): the folders must be --samples, in that order. Stops when the libraries' targets
# differ (tximport's check) or a target has no gene in --txinfo (summarizeToGene would drop it).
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
parser$add_argument("--outdir", required = TRUE, help = "the folder for the six tables")
args <- parser$parse_args()

# The gene order is tximport's (factor levels, then rowsum): collate as bytes, so it does not depend on the host's locale
invisible(Sys.setlocale("LC_COLLATE", "C"))

files <- args$quant
names(files) <- basename(dirname(files))
if (!identical(unname(names(files)), args$samples))
    stop("the quantification folders must be the workflow's samples in its order (", paste(args$samples, collapse = ", "),
         "), got ", paste(names(files), collapse = ", "))

txinfo <- fread(args$txinfo, sep = "\t", colClasses = "character", na.strings = NULL, select = c("transcript_id", "gene_id"))
txi <- tryCatch(tximport(files, type = "salmon", txOut = TRUE, dropInfReps = TRUE),
                error = function(e) stop("tximport on the quant.sf files (a library whose targets differ from the first's stops it): ",
                                         conditionMessage(e), call. = FALSE))
missing <- setdiff(rownames(txi$counts), txinfo$transcript_id[txinfo$gene_id != ""])
if (length(missing))
    stop(length(missing), " quantified targets have no gene in ", args$txinfo, ": ", paste(head(missing, 10), collapse = ", "))
gene <- summarizeToGene(txi, as.data.frame(txinfo))

write_table <- function(m, id, name) {
    out <- data.table(rownames(m), apply(m, 2, sprintf, fmt = "%.17g"))
    setnames(out, c(id, colnames(m)))
    fwrite(out, file.path(args$outdir, name), sep = "\t", quote = FALSE, compress = "gzip")
}
dir.create(args$outdir, showWarnings = FALSE, recursive = TRUE)
for (kind in c("counts", "abundance", "length")) {
    write_table(txi[[kind]], "transcript_id", paste0("tx_", kind, ".tsv.gz"))
    write_table(gene[[kind]], "gene_id", paste0("gene_", kind, ".tsv.gz"))
}
