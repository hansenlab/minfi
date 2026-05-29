# SPDX-FileCopyrightText: Local development utility, not part of the minfi package
# SPDX-License-Identifier: Artistic-2.0
#
# Head-to-head: two ways to produce norm_betas.RDS + Mvalues.RDS from a
# normbetas GDS node.
#
#   Path A (current in pipeline.r):
#       b <- gds[, ]                # one full-matrix read into RAM
#       saveRDS(b, "norm_betas.RDS")
#       b <- log2(b / (1 - b))      # in-place transform, no extra alloc
#       saveRDS(b, "Mvalues.RDS")
#
#   Path B (apply.gdsn + chunked compute, the item-7 hypothesis):
#       add.gdsn(gds, "mvalues", ...)
#       apply.gdsn(normbetas, FUN = log2(b/(1-b)),
#                  target.node = mvalues, margin = 2L)
#       b <- gds[normbetas, ]       # one full-matrix read for the RDS
#       saveRDS(b, "norm_betas.RDS")
#       m <- gds[mvalues, ]          # second full-matrix read for the RDS
#       saveRDS(m, "Mvalues.RDS")
#
# We measure wall time + peak Vcells (R's view of allocated vector
# memory) for both paths on a synthetic normbetas matrix. The two output
# files must be byte-equivalent (all.equal) for the comparison to mean
# anything.

suppressPackageStartupMessages({
    library(gdsfmt)
})
# Use gdsfmt directly (not bigmelon's wrappers) so the synthetic GDS we
# build for the test doesn't have to carry bigmelon's "paths" / "fData"
# / "pData" boilerplate -- only the normbetas + mvalues nodes that the
# benchmark touches.
index.gdsn  <- gdsfmt::index.gdsn
read.gdsn   <- gdsfmt::read.gdsn
add.gdsn    <- gdsfmt::add.gdsn
apply.gdsn  <- gdsfmt::apply.gdsn
openfn.gds  <- gdsfmt::openfn.gds
closefn.gds <- gdsfmt::closefn.gds
createfn.gds <- gdsfmt::createfn.gds

args <- commandArgs(trailingOnly = TRUE)
N      <- if (length(args) >= 1) as.integer(args[1]) else 200L
n_loci <- if (length(args) >= 2) as.integer(args[2]) else 400000L
cat(sprintf("M-value benchmark: %d loci x %d samples\n", n_loci, N))

source("dev/scratch_dir.R")
tmp <- .scratch_dir("mvalue_bench")
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

cat("Generating synthetic normbetas matrix and seeding a GDS ...\n")
set.seed(1L)
b <- matrix(runif(n_loci * N, min = 0.001, max = 0.999),
            nrow = n_loci, ncol = N)

seed_gds <- function() {
    p <- file.path(tmp, "study.gds")
    g <- createfn.gds(p)
    add.gdsn(g, "normbetas", val = b,
             storage = "double")
    closefn.gds(g)
    p
}

peak_vcells_mb <- function() {
    # gc() returns six unnamed columns; col 6 = max-used in Mb.
    gc(reset = FALSE)["Vcells", 6L]
}
reset_peak <- function() {
    gc(reset = TRUE, full = TRUE, verbose = FALSE)
    invisible()
}

run_path_A <- function() {
    p <- seed_gds()
    gds <- openfn.gds(p, readonly = FALSE)
    out_norm <- file.path(tmp, "norm_betas_A.RDS")
    out_mval <- file.path(tmp, "Mvalues_A.RDS")
    reset_peak()
    t <- system.time({
        b <- read.gdsn(index.gdsn(gds, "normbetas"))
        saveRDS(b, file = out_norm, compress = FALSE)
        b <- log2(b / (1 - b))
        saveRDS(b, file = out_mval, compress = FALSE)
        rm(b)
    })[["elapsed"]]
    pk <- peak_vcells_mb()
    closefn.gds(gds)
    list(elapsed = t, peak_mb = pk, norm = out_norm, mval = out_mval)
}

run_path_B <- function(chunk_cols = 32L) {
    p <- seed_gds()
    gds <- openfn.gds(p, readonly = FALSE)
    out_norm <- file.path(tmp, "norm_betas_B.RDS")
    out_mval <- file.path(tmp, "Mvalues_B.RDS")
    reset_peak()
    t <- system.time({
        # Build the mvalues node inside the GDS via an explicit chunked
        # loop: read a column block from normbetas, compute log2(b/(1-b)),
        # write to mvalues. Peak memory in this phase is bounded by
        # chunk_cols * n_loci doubles (~50-100 MB for sensible chunks).
        src <- index.gdsn(gds, "normbetas")
        add.gdsn(gds, "mvalues",
                 valdim = c(n_loci, N),
                 storage = "double")
        dst <- index.gdsn(gds, "mvalues")
        starts <- seq.int(1L, N, by = chunk_cols)
        for (s in starts) {
            cnt <- min(chunk_cols, N - s + 1L)
            block <- read.gdsn(src, start = c(1L, s), count = c(n_loci, cnt))
            block <- log2(block / (1 - block))
            write.gdsn(dst, block, start = c(1L, s), count = c(n_loci, cnt))
        }
        # Export both nodes to RDS (each still needs a full-matrix read
        # because saveRDS is atomic and does not support chunked writes).
        b <- read.gdsn(src)
        saveRDS(b, file = out_norm, compress = FALSE)
        rm(b)
        m <- read.gdsn(dst)
        saveRDS(m, file = out_mval, compress = FALSE)
        rm(m)
    })[["elapsed"]]
    pk <- peak_vcells_mb()
    closefn.gds(gds)
    list(elapsed = t, peak_mb = pk, norm = out_norm, mval = out_mval)
}

cat("\n---- run Path A (in-RAM, current in pipeline.r) ----\n")
A <- run_path_A()
cat(sprintf("  elapsed: %.2fs   peak Vcells: %.0f MB\n",
            A$elapsed, A$peak_mb))

cat("\n---- run Path B (apply.gdsn, item-7 proposal) ----\n")
B <- run_path_B()
cat(sprintf("  elapsed: %.2fs   peak Vcells: %.0f MB\n",
            B$elapsed, B$peak_mb))

# Path C: chunked compute, NO RDS exports. Shows the *true* RAM ceiling
# if downstream code can be persuaded to read normbetas/mvalues from the
# GDS instead of from RDS files. We don't compare wall-time directly to
# A/B because we are doing strictly less work -- this column exists
# purely to quantify how much of the in-RAM matrix peak comes from the
# saveRDS step itself.
run_path_C <- function(chunk_cols = 32L) {
    p <- seed_gds()
    gds <- openfn.gds(p, readonly = FALSE)
    reset_peak()
    t <- system.time({
        src <- index.gdsn(gds, "normbetas")
        add.gdsn(gds, "mvalues",
                 valdim = c(n_loci, N),
                 storage = "double")
        dst <- index.gdsn(gds, "mvalues")
        starts <- seq.int(1L, N, by = chunk_cols)
        for (s in starts) {
            cnt <- min(chunk_cols, N - s + 1L)
            block <- read.gdsn(src, start = c(1L, s), count = c(n_loci, cnt))
            block <- log2(block / (1 - block))
            write.gdsn(dst, block, start = c(1L, s), count = c(n_loci, cnt))
        }
    })[["elapsed"]]
    pk <- peak_vcells_mb()
    closefn.gds(gds)
    list(elapsed = t, peak_mb = pk)
}
cat("\n---- run Path C (chunked compute, NO RDS export) ----\n")
C <- run_path_C()
cat(sprintf("  elapsed: %.2fs   peak Vcells: %.0f MB\n",
            C$elapsed, C$peak_mb))

cat("\n---- equivalence sanity ----\n")
norm_A <- readRDS(A$norm); norm_B <- readRDS(B$norm)
mval_A <- readRDS(A$mval); mval_B <- readRDS(B$mval)
cat(sprintf("  norm_betas matches: %s\n",
            if (isTRUE(all.equal(norm_A, norm_B,
                                  tolerance = 1e-12,
                                  check.attributes = FALSE)))
                "PASS" else "FAIL"))
cat(sprintf("  Mvalues    matches: %s\n",
            if (isTRUE(all.equal(mval_A, mval_B,
                                  tolerance = 1e-12,
                                  check.attributes = FALSE)))
                "PASS" else "FAIL"))

cat("\n---- summary ----\n")
cat(sprintf("  Path A (in-RAM, current)      : %6.2fs  / %5.0f MB peak\n",
            A$elapsed, A$peak_mb))
cat(sprintf("  Path B (apply.gdsn + RDS)     : %6.2fs  / %5.0f MB peak  (%.2fx wall, %.2fx peak vs A)\n",
            B$elapsed, B$peak_mb,
            B$elapsed / A$elapsed,
            B$peak_mb / A$peak_mb))
cat(sprintf("  Path C (chunked, no RDS)      : %6.2fs  / %5.0f MB peak  (%.2fx wall, %.2fx peak vs A)\n",
            C$elapsed, C$peak_mb,
            C$elapsed / A$elapsed,
            C$peak_mb / A$peak_mb))
