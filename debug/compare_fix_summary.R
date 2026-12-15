## Summarise the runs produced by compare_fix.R.
## Usage: Rscript compare_fix_summary.R <outdir>
outdir <- commandArgs(TRUE)[1]
bfdr <- function(b) { p <- 1 - b; o <- order(p); q <- cumsum(p[o]) / seq_along(o); q[order(o)] }
get <- function(tag, scen, seed) readRDS(file.path(outdir, sprintf("%s_%s_%d_res.rds", tag, scen, seed)))

for (scen in c("A", "B")) {
  cat("\n================ scenario", scen, "================\n")
  r <- list(old1 = get("old", scen, 1), old2 = get("old", scen, 2),
            new1 = get("new", scen, 1), new2 = get("new", scen, 2))
  Ytrue <- r$new1$Ytrue; Z <- r$new1$Z; S <- ncol(Z)

  cat("\n-- mixture components per study (mean over iterations; max over iterations and studies)\n")
  for (n in names(r)) cat(sprintf("  %s: positive mean %.1f max %d | negative mean %.1f max %d\n", n,
      mean(r[[n]]$nPos), max(r[[n]]$nPos), mean(r[[n]]$nNeg), max(r[[n]]$nNeg)))

  cat("\n-- gamma after burn-in\n")
  for (n in names(r)) { g <- r[[n]]$gamma[-seq_len(r[[n]]$burnin)]
    cat(sprintf("  %s: mean %.4f  sd %.5f  acceptance %.2f\n", n, mean(g), sd(g), mean(diff(g) != 0))) }

  cat("\n-- Pr(gene DE in >= k studies): mean and max |difference| over genes\n")
  pairs <- list(c("old1", "new1"), c("old2", "new2"), c("new1", "new2"), c("old1", "old2"))
  for (k in c(1, 2, 5)) for (p in pairs) { d <- abs(r[[p[1]]]$HSall[, k] - r[[p[2]]]$HSall[, k])
    cat(sprintf("  k=%d  %s vs %s: mean %.4f  max %.3f\n", k, p[1], p[2], mean(d), max(d))) }

  cat("\n-- genes called at Bayesian FDR 5% (DE in >= 1 study), and true FDR / power\n")
  truth <- rowSums(Ytrue != 0) >= 1
  call <- lapply(r, function(x) bfdr(x$HSall[, 1]) <= 0.05)
  for (n in names(r)) cat(sprintf("  %s: %d called, true FDR %.3f, power %.3f\n", n, sum(call[[n]]),
      mean(!truth[call[[n]]]), sum(truth & call[[n]]) / sum(truth)))
  for (p in pairs) cat(sprintf("  %s vs %s: %d called by exactly one of the two\n", p[1], p[2],
      sum(call[[p[1]]] != call[[p[2]]])))

  cat("\n-- per gene-study Pr(Y != 0), by sign of Z (1000 samples, so Monte Carlo noise is larger)\n")
  for (p in pairs) { d <- abs(r[[p[1]]]$deProbShort - r[[p[2]]]$deProbShort)
    cat(sprintf("  %s vs %s: Z<0 mean %.4f max %.3f | Z>0 mean %.4f max %.3f\n", p[1], p[2],
        mean(d[Z < 0]), max(d[Z < 0]), mean(d[Z > 0]), max(d[Z > 0]))) }
  cat("  signed mean difference, truly negative-DE cells (old1 - new1):",
      round(mean((r$old1$deProbShort - r$new1$deProbShort)[Ytrue == -1]), 4), "\n")
  cat("  signed mean difference, null cells with Z<0   (old1 - new1):",
      round(mean((r$old1$deProbShort - r$new1$deProbShort)[Ytrue == 0 & Z < 0]), 4), "\n")
  cat("  mean Pr(Y != 0) in truly DE cells, negative / positive:\n")
  for (n in names(r)) cat(sprintf("    %s: %.4f / %.4f\n", n,
      mean(r[[n]]$deProbShort[Ytrue == -1]), mean(r[[n]]$deProbShort[Ytrue == 1])))
}
