# SPDX-FileCopyrightText: Local development utility, not part of the minfi package
# SPDX-License-Identifier: Artistic-2.0
#
# Demonstrates the "normalise once, re-analyse many times" pattern.
# Phase 1: process.metharray reads every IDAT, does detection-p QC,
#          applies probe drop, and writes the result to study.gds.
# Phase 2: subsequent script runs open the GDS file and pull whatever
#          they need (betas, methylated, etc.) without ever touching
#          the IDATs again.

suppressPackageStartupMessages({
    library(minfi); library(minfiData)
    library(BiocParallel); library(DelayedArray)
    library(illuminaio); library(bigmelon); library(gdsfmt)
})

local_env <- new.env(parent = asNamespace("minfi"))
sys.source("R/zzz.R",                 envir = local_env)
sys.source("R/read.meth.R",           envir = local_env)
sys.source("R/read.meth.streaming.R", envir = local_env)
process.metharray <- local_env$process.metharray

source("dev/scratch_dir.R")
tmp <- .scratch_dir("normalize_once")
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
src_basenames <- sub("_Grn\\.idat$", "",
    list.files(system.file("extdata", package = "minfiData"),
               pattern = "_Grn\\.idat$", recursive = TRUE, full.names = TRUE))
N <- 30L
fabricated <- character(N)
for (i in seq_len(N)) {
    s <- src_basenames[[((i - 1L) %% length(src_basenames)) + 1L]]
    d <- file.path(tmp, sprintf("sample_%06d", i))
    file.symlink(paste0(s, "_Grn.idat"), paste0(d, "_Grn.idat"))
    file.symlink(paste0(s, "_Red.idat"), paste0(d, "_Red.idat"))
    fabricated[i] <- d
}
gds_path <- file.path(tmp, "study.gds")

cat("====== Phase 1: normalise once (read all IDATs to GDS) ======\n")
t_norm <- system.time(
    process.metharray(fabricated, gds_path = gds_path,
                         verbose = 0L,
                         BPPARAM = MulticoreParam(workers = 4))
)[["elapsed"]]
gds_size_mb <- file.size(gds_path) / (1024 * 1024)
cat(sprintf("  Phase 1 elapsed: %.2fs  (GDS file: %.1f MB)\n",
            t_norm, gds_size_mb))

reanalyse <- function(label) {
    cat(sprintf("\n====== Phase 2 (%s): re-open + pull values ======\n", label))
    t <- system.time({
        gds   <- openfn.gds(gds_path, readonly = TRUE)
        betas <- read.gdsn(index.gdsn(gds, "betas"))
        meth  <- read.gdsn(index.gdsn(gds, "methylated"))
        # Stand-in for a small analysis: per-sample mean beta
        per_sample_mean <- colMeans(betas, na.rm = TRUE)
        closefn.gds(gds)
    })[["elapsed"]]
    cat(sprintf("  Phase 2 elapsed: %.2fs  (%dx faster than Phase 1)\n",
                t, round(t_norm / t)))
    cat(sprintf("  per-sample mean betas range: [%.4f, %.4f]\n",
                min(per_sample_mean), max(per_sample_mean)))
    invisible(per_sample_mean)
}
v1 <- reanalyse("first re-run")
v2 <- reanalyse("second re-run")
v3 <- reanalyse("third re-run")
stopifnot(identical(v1, v2), identical(v2, v3))
cat("\nALL THREE RE-RUNS PRODUCED IDENTICAL RESULTS\n")
