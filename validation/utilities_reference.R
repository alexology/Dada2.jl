# Reference outputs of R dada2 for test/fixtures/utilities: filterAndTrim
# with trimRight, minQ and orient.fwd; collapseNoMismatch;
# mergeSequenceTables; removePrimers.
# Run from the repository root: Rscript validation/utilities_reference.R
suppressPackageStartupMessages({library(dada2); library(ShortRead)})
set.seed(20261222)
out <- file.path("test", "fixtures", "utilities")
unlink(out, recursive=TRUE)
dir.create(out, recursive=TRUE)
nt <- c("A","C","G","T")
rseq <- function(n) paste(sample(nt, n, TRUE), collapse="")
rcs <- function(x) as.character(reverseComplement(DNAString(x)))
write_fastq <- function(path, ids, seqs, quals) {
  con <- gzfile(path, "w")
  writeLines(paste0("@", ids, "\n", seqs, "\n+\n", quals), con)
  close(con)
}
qstring <- function(n, mean) {
  q <- pmin(41, pmax(2, round(rnorm(n, mean, 7))))
  rawToChar(as.raw(q + 33))
}

## 1. filterAndTrim: trimRight, minQ, orient.fwd (single and paired).
orient <- "GTGCCAGCAGC"
nreads <- 400
ids <- sprintf("r%d", seq_len(nreads))
seqF <- character(nreads); seqR <- character(nreads); qF <- character(nreads); qR <- character(nreads)
for(i in seq_len(nreads)) {
  len <- sample(c(60:180, 250), 1)
  core <- rseq(len)
  kind <- sample(1:4, 1)  # 1 oriented, 2 reverse, 3 no primer, 4 N inside
  s <- switch(kind, paste0(orient, core), rcs(paste0(orient, core)), core,
              paste0(orient, sub("^(.{10}).", "\\1N", core)))
  seqF[i] <- s; qF[i] <- qstring(nchar(s), 30)
  r <- if(kind == 2) paste0(orient, rseq(sample(80:160, 1))) else rseq(sample(80:160, 1))
  seqR[i] <- r; qR[i] <- qstring(nchar(r), 28)
}
write_fastq(file.path(out, "filter_F.fastq.gz"), paste0(ids, " 1:N:0:1"), seqF, qF)
write_fastq(file.path(out, "filter_R.fastq.gz"), paste0(ids, " 2:N:0:1"), seqR, qR)
fin <- file.path(out, "filter_F.fastq.gz"); rin <- file.path(out, "filter_R.fastq.gz")
single <- list(
  trimright = list(trimRight=15, minLen=20),
  minq = list(minQ=12, truncQ=2, trimLeft=3),
  combined = list(trimLeft=4, trimRight=9, truncLen=100, minQ=8, maxEE=3),
  orient = list(orient.fwd=orient, trimRight=5, n=50),
  orient_minq = list(orient.fwd=orient, minQ=15, truncQ=10, n=1e5))
for(name in names(single)) {
  o <- file.path(out, paste0("single_", name, ".fastq.gz"))
  res <- do.call(filterAndTrim, c(list(fwd=fin, filt=o, rm.phix=TRUE), single[[name]]))
  writeLines(as.character(res[1, ]), file.path(out, paste0("single_", name, "_stats.txt")))
}
paired <- list(
  trimright = list(trimRight=c(5, 12), minLen=20),
  minq = list(minQ=c(10, 14), truncQ=2),
  orient = list(orient.fwd=orient, trimRight=c(3, 7), minQ=c(5, 6), n=64))
for(name in names(paired)) {
  o1 <- file.path(out, paste0("paired_", name, "_F.fastq.gz"))
  o2 <- file.path(out, paste0("paired_", name, "_R.fastq.gz"))
  res <- do.call(filterAndTrim, c(list(fwd=fin, filt=o1, rev=rin, filt.rev=o2), paired[[name]]))
  writeLines(as.character(res[1, ]), file.path(out, paste0("paired_", name, "_stats.txt")))
}

## 2. collapseNoMismatch and mergeSequenceTables on random tables of
##    sequences with shifts, length variants, substitutions and ties.
write_table <- function(tab, path) {
  write.table(cbind(sample=rownames(tab), as.data.frame(tab)), path, sep="\t", quote=FALSE,
              row.names=FALSE, col.names=c("sample", colnames(tab)))
}
make_table <- function(nsamp, base, prefix) {
  seqs <- character(0)
  for(b in base) {
    seqs <- c(seqs, b, substr(b, 1, nchar(b) - sample(1:6, 1)), substr(b, sample(2:5, 1), nchar(b)),
              paste0(b, rseq(sample(1:4, 1))), paste0(rseq(3), b))
    x <- strsplit(b, "")[[1]]; k <- sample(30:nchar(b), 1); x[k] <- sample(setdiff(nt, x[k]), 1)
    seqs <- c(seqs, paste(x, collapse=""))
    x <- strsplit(b, "")[[1]]; seqs <- c(seqs, paste(x[-sample(30:nchar(b), 1)], collapse=""))
    # Shifted on both sides: collapsed only if the overlap reaches minOverlap.
    seqs <- c(seqs, paste0(substr(b, 6, nchar(b)), rseq(4)))
  }
  seqs <- unique(seqs)
  tab <- matrix(sample(c(0L, 0L, 1L, 2L, 5L, 10L, 30L, 100L), nsamp * length(seqs), TRUE), nsamp)
  tab[, sample(ncol(tab), 3)] <- 7L  # tied totals across columns
  colnames(tab) <- seqs
  # Unrelated sequences with tied totals in different numbers of samples.
  ties <- replicate(4, rseq(70))
  tied <- sapply(1:4, function(k) { k <- min(k, nsamp); v <- integer(nsamp); v[seq_len(k)] <- 12L %/% k; v })
  colnames(tied) <- ties
  tab <- cbind(tab, tied)
  rownames(tab) <- paste0(prefix, seq_len(nsamp))
  tab
}
bases <- replicate(6, rseq(sample(60:90, 1)))
for(k in 1:3) {
  tab <- make_table(4, sample(bases, 4), paste0("t", k, "s"))
  write_table(tab, file.path(out, sprintf("table%d.tsv", k)))
  write_table(collapseNoMismatch(tab), file.path(out, sprintf("collapse%d.tsv", k)))
  write_table(collapseNoMismatch(tab, minOverlap=100, orderBy="nsamples"),
              file.path(out, sprintf("collapse%d_nsamples.tsv", k)))
  write_table(collapseNoMismatch(tab, vec=FALSE, orderBy=NULL),
              file.path(out, sprintf("collapse%d_novec.tsv", k)))
}
t1 <- as.matrix(read.table(file.path(out, "table1.tsv"), header=TRUE, sep="\t", row.names=1, check.names=FALSE))
t2 <- as.matrix(read.table(file.path(out, "table2.tsv"), header=TRUE, sep="\t", row.names=1, check.names=FALSE))
t3 <- make_table(3, sample(bases, 3), "t1s")  # shares sample names with table 1
colnames(t3)[1:4] <- sapply(colnames(t1)[1:4], rcs)  # reverse complements of t1 sequences
t3 <- t3[, !duplicated(colnames(t3)), drop=FALSE]
write_table(t3, file.path(out, "table_rc.tsv"))
write_table(mergeSequenceTables(t1, t2), file.path(out, "merge12.tsv"))
write_table(mergeSequenceTables(t1, t2, orderBy="nsamples"), file.path(out, "merge12_nsamples.tsv"))
write_table(mergeSequenceTables(t1, t2, orderBy=NULL), file.path(out, "merge12_none.tsv"))
write_table(mergeSequenceTables(t1, t2, t3, repeats="sum", tryRC=TRUE), file.path(out, "merge_rc_sum.tsv"))
write_table(mergeSequenceTables(t1, t3, repeats="sum"), file.path(out, "merge_sum.tsv"))

## 3. removePrimers: primers with IUPAC codes, mismatches, both strands,
##    matches at the read ends and N in the reads.
pf <- "AGRGTTYGATYMTGGCTCAG"; pr <- "RGYTACCTTGTTACGACTT"
pr_in_read <- rcs(pr)
concrete <- function(p) {
  map <- list(R=c("A","G"), Y=c("C","T"), M=c("A","C"), K=c("G","T"), S=c("C","G"), W=c("A","T"))
  x <- strsplit(p, "")[[1]]
  for(i in seq_along(x)) if(!is.null(map[[x[i]]])) x[i] <- sample(map[[x[i]]], 1)
  paste(x, collapse="")
}
mutate <- function(s, k) {
  x <- strsplit(s, "")[[1]]
  for(j in seq_len(k)) { i <- sample(length(x), 1); x[i] <- sample(setdiff(c(nt, "N"), x[i]), 1) }
  paste(x, collapse="")
}
nreads <- 300
seqs <- character(nreads)
for(i in seq_len(nreads)) {
  f <- mutate(concrete(pf), sample(0:3, 1, prob=c(0.5, 0.25, 0.15, 0.1)))
  r <- mutate(rcs(concrete(pr)), sample(0:3, 1, prob=c(0.5, 0.25, 0.15, 0.1)))
  ins <- rseq(sample(c(1, 2, 150:300), 1))
  kind <- sample(1:6, 1)
  s <- switch(kind,
    paste0(rseq(sample(0:5, 1)), f, ins, r, rseq(sample(0:5, 1))),
    paste0(substr(f, 2, nchar(f)), ins, r),                 # primer cut at the start
    paste0(f, ins, substr(r, 1, nchar(r) - 1)),             # primer cut at the end
    rcs(paste0(f, ins, r)),                                 # other strand
    paste0(f, ins, r, rseq(5), f),                          # two forward matches
    paste0(rseq(20), ins))                                  # no primer
  seqs[i] <- s
}
write_fastq(file.path(out, "primers.fastq.gz"), sprintf("p%d", seq_len(nreads)), seqs,
            sapply(nchar(seqs), qstring, mean=32))
write_fastq(file.path(out, "primers_none.fastq.gz"), sprintf("q%d", 1:20), replicate(20, rseq(200)),
            replicate(20, qstring(200, 30)))
pin <- file.path(out, "primers.fastq.gz")
cases <- list(
  both = list(primer.fwd=pf, primer.rev=pr_in_read),
  fwdonly = list(primer.fwd=pf),
  exact = list(primer.fwd=concrete(pf), primer.rev=rcs(concrete(pr)), max.mismatch=1),
  noorient = list(primer.fwd=pf, primer.rev=pr_in_read, orient=FALSE, max.mismatch=3),
  notrim = list(primer.fwd=pf, primer.rev=pr_in_read, trim.fwd=FALSE, trim.rev=FALSE, max.mismatch=0))
info <- character(0)
for(name in names(cases)) {
  o <- file.path(out, paste0("primers_", name, ".fastq.gz"))
  res <- do.call(removePrimers, c(list(fn=pin, fout=o), cases[[name]]))
  info <- c(info, paste(name, cases[[name]]$primer.fwd,
                        if(is.null(cases[[name]]$primer.rev)) "-" else cases[[name]]$primer.rev,
                        res[1, 1], res[1, 2], sep="\t"))
}
o <- file.path(out, "primers_nohit.fastq.gz")
res <- suppressWarnings(removePrimers(file.path(out, "primers_none.fastq.gz"), o, pf))
info <- c(info, paste("nohit", pf, "-", res[1, 1], res[1, 2], file.exists(o), sep="\t"))
writeLines(info, file.path(out, "primers_info.tsv"))
writeLines(c(paste("R", getRversion()), paste("dada2", packageVersion("dada2")),
             paste("ShortRead", packageVersion("ShortRead")), paste("Biostrings", packageVersion("Biostrings"))),
           file.path(out, "versions.txt"))
