# Usage: Rscript dada2.R <trimmed dir> <out.tsv> <track.tsv> <threads> <maxEE> <min overlap>. Paired files: <sample>_R1.fastq.gz / <sample>_R2.fastq.gz
suppressPackageStartupMessages(library(dada2)); a <- commandArgs(TRUE); th <- as.integer(a[4]); ee <- as.numeric(a[5]); set.seed(100)
f <- sort(list.files(a[1], "_R1.fastq.gz$", full.names = TRUE)); r <- sub("_R1.fastq.gz$", "_R2.fastq.gz", f); s <- sub("_R1.fastq.gz$", "", basename(f))
fd <- file.path(a[1], "filtered"); ff <- file.path(fd, basename(f)); fr <- file.path(fd, basename(r)); names(ff) <- names(fr) <- s
n <- filterAndTrim(f, ff, r, fr, maxN = 0, maxEE = c(ee, ee), truncQ = 2, minLen = 80, rm.phix = TRUE, multithread = th)
k <- file.exists(ff) & file.exists(fr); if (!any(k)) stop("no reads left after quality filtering"); ff <- ff[k]; fr <- fr[k]
df <- dada(ff, learnErrors(ff, multithread = th, verbose = 0), pool = "pseudo", multithread = th, verbose = 0); dr <- dada(fr, learnErrors(fr, multithread = th, verbose = 0), pool = "pseudo", multithread = th, verbose = 0)
if (is(df, "dada")) { df <- setNames(list(df), names(ff)); dr <- setNames(list(dr), names(ff)) }
m <- mergePairs(df, ff, dr, fr, minOverlap = as.integer(a[6]), trimOverhang = TRUE)   # trimOverhang: a long read can run a few letters into the other primer
 if (is.data.frame(m)) m <- setNames(list(m), names(ff))
st <- makeSequenceTable(m); nc <- if (ncol(st) > 0) removeBimeraDenovo(st, method = "consensus", multithread = th) else st
t <- data.frame(sample = s, filtered = n[, 2], merged = 0, non_chimeric = 0); t$merged[match(rownames(st), s)] <- rowSums(st); t$non_chimeric[match(rownames(nc), s)] <- rowSums(nc)
write.table(t, a[3], sep = "\t", quote = FALSE, row.names = FALSE)
x <- which(nc > 0, arr.ind = TRUE); write.table(data.frame(seq = colnames(nc)[x[, 2]], sample = rownames(nc)[x[, 1]], n = nc[x]), a[2], sep = "\t", quote = FALSE, row.names = FALSE)
