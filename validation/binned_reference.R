# Reference outputs of R makeBinnedQualErrfun for test/fixtures/binned.
# Run from the repository root: Rscript validation/binned_reference.R
# 1. The error function on random transition matrices with binned support
#    (NovaSeq bins 2, 12, 23, 37), including unobserved tails and bins.
# 2. learnErrors with that function on three simulated samples whose
#    qualities take only the binned values, unpooled and pseudo-pooled.
suppressPackageStartupMessages(library(dada2))
set.seed(20261221)
out <- file.path("test", "fixtures", "binned")
unlink(out, recursive=TRUE)
dir.create(out, recursive=TRUE)
bins <- c(2, 12, 23, 37)
errfun <- makeBinnedQualErrfun(bins)
nt <- c("A","C","G","T")
names16 <- paste0(rep(nt, each=4), "2", nt)
write17 <- function(x, path) write.table(matrix(sprintf("%.17g", x), nrow(x)), path, sep="\t",
                                         quote=FALSE, row.names=FALSE, col.names=FALSE)

# 1. Random transition matrices, 41 qualities. Counts only at binned
#    qualities, or also at a few non-binned ones (mean qualities); some
#    sources lack the lowest or the highest bins (flat extension).
nmat <- 40
for(k in seq_len(nmat)) {
  trans <- matrix(0L, 16, 41, dimnames=list(names16, 0:40))
  support <- if(k %% 2 == 0) bins else sort(unique(c(bins, sample(3:36, 6))))
  for(from in 1:4) {
    used <- support
    if(k %% 5 == 1) used <- used[used != 2]
    if(k %% 7 == 3) used <- used[used != 37]
    for(q in used) {
      tot <- sample(c(0L, 5L, 200L, 1e5L), 1, prob=c(0.05, 0.15, 0.3, 0.5))
      if(q %in% c(12, 23)) tot <- max(tot, 5L)  # interior bins observed
      if(q == max(used) || q == min(used)) tot <- max(tot, 5L)
      perr <- 10^(-q/10)
      errs <- rbinom(3, tot, perr/3)
      if(sum(errs) > tot) errs <- c(0L, 0L, 0L)
      rows <- 4*(from-1) + 1:4
      trans[rows, q+1] <- 0L
      trans[rows[-from], q+1] <- errs
      trans[rows[from], q+1] <- tot - sum(errs)
    }
  }
  write.table(trans, file.path(out, sprintf("trans%02d.tsv", k)), sep="\t",
              row.names=FALSE, col.names=FALSE)
  write17(errfun(trans), file.path(out, sprintf("err%02d.tsv", k)))
}

# 2. Simulated samples with binned qualities.
mutate <- function(x, nsub) {
  for(k in seq_len(nsub)) { i <- sample(length(x), 1); x[i] <- sample(setdiff(nt, x[i]), 1) }
  x
}
binq <- function(q) bins[findInterval(q, c(-Inf, 7, 18, 30, Inf))]
files <- character(0)
for(s in 1:3) {
  truths <- list(sample(nt, 120, TRUE))
  for(t in 2:6) truths[[t]] <- mutate(truths[[sample(t-1, 1)]], sample(1:4, 1))
  abund <- round(10^runif(6, 1, 2.6))
  reads <- character(0); quals <- character(0)
  for(t in seq_along(truths)) for(r in seq_len(abund[t])) {
    x <- truths[[t]]
    q <- binq(rnorm(120, 34, 7) - seq_len(120)/10)
    err <- runif(120) < 10^(-q/10)
    x[err] <- sapply(x[err], function(b) sample(setdiff(nt, b), 1))
    reads <- c(reads, paste(x, collapse="")); quals <- c(quals, rawToChar(as.raw(q+33)))
  }
  path <- file.path(out, sprintf("sample%d.fastq.gz", s))
  con <- gzfile(path, "w")
  writeLines(paste0("@s", s, "r", seq_along(reads), "\n", reads, "\n+\n", quals), con)
  close(con)
  files <- c(files, path)
}
for(mode in c("unpooled", "pseudo")) {
  e <- learnErrors(files, errorEstimationFunction=errfun, multithread=FALSE, verbose=FALSE,
                   pool=if(mode == "pseudo") "pseudo" else FALSE)
  write17(e$err_out, file.path(out, paste0(mode, "_err.tsv")))
  write.table(e$trans, file.path(out, paste0(mode, "_trans.tsv")), sep="\t",
              row.names=FALSE, col.names=FALSE)
  writeLines(as.character(length(e$err_in)), file.path(out, paste0(mode, "_info.txt")))
}
writeLines(c(paste("R", getRversion()), paste("dada2", packageVersion("dada2")),
             paste("bins", paste(bins, collapse=" "))),
           file.path(out, "versions.txt"))
