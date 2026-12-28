# Classical multidimensional scaling (R cmdscale) of 1 - jaccard.similarity of every region, pairs without a row at distance 1.
# Usage: Rscript 07-cmdscale.R WORKDIR SCRATCH OUT
a <- commandArgs(TRUE); r <- unlist(lapply(c("genes", "windows"), function(s) vapply(strsplit(readLines(file.path(a[1], "bed", paste0(s, ".bed"))), "\t"), `[`, "", 4)))
out <- file(a[3], "w"); writeLines("region\tgroup\trank\tvalue", out)
for (n in r) {
  t <- read.delim(file.path(a[2], "impg", n, "hap"), check.names = FALSE, comment.char = "", quote = ""); g <- sort(unique(t$group.a), method = "radix")
  D <- matrix(1, length(g), length(g), dimnames = list(g, g)); D[cbind(t$group.a, t$group.b)] <- 1 - t$jaccard.similarity; diag(D) <- 0
  k <- min(10, length(g) - 1); if (k < 1) next
  p <- suppressWarnings(cmdscale(D, k = k, eig = TRUE)$points)
  for (i in seq_len(ncol(p))) writeLines(sprintf("%s\t%s\t%d\t%.10f", n, g, i, p[, i]), out)
}
close(out)
