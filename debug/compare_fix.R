## Compare the original sampler with the fixed one (branch fix-sampler).
## One run = one package build x one scenario x one seed.
##
## Usage: Rscript compare_fix.R <lib> <tag> <scenario A|B> <seed> <outdir> [niter] [burnin]
##   <lib>  library where that build of BayesMP is installed
##   <tag>  label for the build, e.g. "old" or "new"

args <- commandArgs(TRUE)
lib <- args[1]; tag <- args[2]; scen <- args[3]; seed <- as.integer(args[4]); outdir <- args[5]
niter <- if (length(args) >= 6) as.integer(args[6]) else 10000L
burnin <- if (length(args) >= 7) as.integer(args[7]) else 500L
library(BayesMP, lib.loc = lib)

## ---- data: identical for every build and seed within a scenario -------------
set.seed(15213)
G <- 2000; K <- 10; alpha <- 200
piall <- rbeta(G, alpha / G, 1)
delta <- rbeta(G, 1 / 2, 1 / 2)
Ytrue <- replicate(K, apply(cbind(1 - piall, piall * delta, piall * (1 - delta)), 1,
                            function(x) sample(c(0, 1, -1), 1, prob = x)))
if (scen == "A") {            # the example in ?BayesMP: effect size +/- 2
  eff <- matrix(2, G, K)
} else {                      # B: heterogeneous effect sizes in both directions
  eff <- matrix(sample(c(1.5, 3, 5, 8), G * K, replace = TRUE), G, K)
}
Z <- matrix(rnorm(G * K), G, K) + Ytrue * eff

## ---- long run: posterior DE probabilities and gamma -------------------------
base <- file.path(outdir, sprintf("%s_%s_%d_", tag, scen, seed))
set.seed(seed)
tm <- system.time(
  obj <- BayesMP(Z, gamma = 0.1, niter = niter, burnin = burnin, silence = TRUE,
                 fileName = base, writeY = FALSE, writeGamma = TRUE, writeHSall = TRUE)
)
HSall <- as.matrix(read.table(paste0(base, "HSall.txt"))) / (niter - burnin)
gam <- scan(paste0(base, "Gamma.txt"), quiet = TRUE)

## ---- short run: number of mixture components per study and direction --------
niterY <- 1500L; burnY <- 500L
set.seed(seed)
BayesMP(Z, gamma = 0.1, niter = niterY, burnin = burnY, silence = TRUE,
        fileName = paste0(base, "short_"), writeY = TRUE, writeHSall = FALSE)
con <- file(paste0(base, "short_Y.txt"), "r")
nPos <- nNeg <- matrix(NA_integer_, niterY, K)
deProb <- matrix(0, G, K)
for (i in seq_len(niterY)) {
  y <- matrix(scan(con, nlines = 1, quiet = TRUE), G, K)
  nPos[i, ] <- apply(y, 2, function(v) length(unique(v[v > 0])))
  nNeg[i, ] <- apply(y, 2, function(v) length(unique(v[v < 0])))
  if (i > burnY) deProb <- deProb + (y != 0)
}
close(con)
deProb <- deProb / (niterY - burnY)
unlink(paste0(base, "short_Y.txt"))

saveRDS(list(tag = tag, scen = scen, seed = seed, niter = niter, burnin = burnin,
             time = tm[["elapsed"]], HSall = HSall, gamma = gam, piLast = obj$pi,
             nPos = nPos[-seq_len(burnY), ], nNeg = nNeg[-seq_len(burnY), ],
             deProbShort = deProb, Ytrue = Ytrue, Z = Z),
        paste0(base, "res.rds"))
cat(tag, scen, seed, "done in", round(tm[["elapsed"]]), "s\n")
