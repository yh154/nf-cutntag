#!/usr/bin/env Rscript
# TxDb from the GTF + gene table (IDs without version) + gene-level TSS BED.
args <- commandArgs(TRUE)
gtf <- args[1]
suppressPackageStartupMessages({
    library(GenomicRanges)
    library(rtracklayer)
})
make <- if (requireNamespace("txdbmaker", quietly = TRUE)) txdbmaker::makeTxDbFromGFF else GenomicFeatures::makeTxDbFromGFF
txdb <- make(gtf, format = "gtf")
AnnotationDbi::saveDb(txdb, "txdb.sqlite")

g <- import(gtf, format = "gtf")
genes <- g[g$type == "gene"]
if (length(genes) == 0) {
    # GTF without gene records: span of each gene_id's features
    tx <- g[!is.na(g$gene_id)]
    genes <- unlist(range(split(tx, tx$gene_id)))
    first <- tx[match(names(genes), tx$gene_id)]
    mcols(genes) <- mcols(first)
}
pick <- function(...) {
    for (k in c(...)) if (k %in% names(mcols(genes))) return(as.character(mcols(genes)[[k]]))
    rep(NA_character_, length(genes))
}
tab <- data.frame(gene_id = sub("\\.[0-9]+$", "", genes$gene_id),
                  gene_name = pick("gene_name", "gene"),
                  gene_type = pick("gene_type", "gene_biotype"),
                  stringsAsFactors = FALSE)
tab <- tab[!duplicated(tab$gene_id), ]
write.csv(tab, "genes.csv", row.names = FALSE)

coding <- pick("gene_type", "gene_biotype") == "protein_coding"
use <- if (any(coding, na.rm = TRUE)) genes[which(coding)] else genes
tss <- resize(use, width = 1, fix = "start")
bed <- data.frame(as.character(seqnames(tss)), start(tss) - 1, start(tss),
                  sub("\\.[0-9]+$", "", tss$gene_id), 0, as.character(strand(tss)))
bed <- bed[!duplicated(bed[, 1:3]), ]
bed <- bed[order(bed[, 1], bed[, 2]), ]
write.table(bed, "genes_tss.bed", sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
