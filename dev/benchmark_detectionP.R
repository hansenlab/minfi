# SPDX-FileCopyrightText: Local development utility, not part of the minfi package
# SPDX-License-Identifier: Artistic-2.0
#
# Benchmarks detectionP() three ways on a synthetic minfiData cohort:
#   upstream   : minfi::detectionP from the installed Bioconductor build
#   fork (serial)   : this fork's parallelised method with SerialParam
#                     (gets the integer-index hot-loop win but no
#                     parallelism)
#   fork (parallel) : this fork's method with MulticoreParam(4)

suppressPackageStartupMessages({
    library(minfi); library(minfiData)
    library(BiocParallel); library(DelayedArray); library(illuminaio)
})

local_env <- new.env(parent = asNamespace("minfi"))
sys.source("R/zzz.R",        envir = local_env)
sys.source("R/read.meth.R",  envir = local_env)
sys.source("R/detectionP.R", envir = local_env)
read.metharray.local <- local_env$read.metharray
detectionP.local     <- local_env$detectionP

args <- commandArgs(trailingOnly = TRUE)
N      <- if (length(args) >= 1) as.integer(args[1]) else 100L
NCORES <- if (length(args) >= 2) as.integer(args[2]) else 4L
cat(sprintf("detectionP benchmark: N = %d samples, NCORES = %d\n", N, NCORES))

source("dev/scratch_dir.R")
tmp <- .scratch_dir("dp_bench")
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
src_basenames <- sub("_Grn\\.idat$", "",
    list.files(system.file("extdata", package = "minfiData"),
               pattern = "_Grn\\.idat$", recursive = TRUE, full.names = TRUE))
fabricated <- character(N)
for (i in seq_len(N)) {
    s <- src_basenames[[((i - 1L) %% length(src_basenames)) + 1L]]
    d <- file.path(tmp, sprintf("sample_%06d", i))
    file.symlink(paste0(s, "_Grn.idat"), paste0(d, "_Grn.idat"))
    file.symlink(paste0(s, "_Red.idat"), paste0(d, "_Red.idat"))
    fabricated[i] <- d
}

cat("Building rgSet ...\n")
rgSet <- read.metharray.local(fabricated, verbose = 0L,
                              BPPARAM = MulticoreParam(workers = NCORES))

run <- function(label, expr) {
    gc(full = TRUE, verbose = FALSE)
    t <- system.time(val <- expr)
    cat(sprintf("  %-32s elapsed=%6.2fs  user=%6.2fs  sys=%5.2fs\n",
                label, t[["elapsed"]], t[["user.self"]], t[["sys.self"]]))
    invisible(val)
}

cat("\n---- benchmarks ----\n")
detP_up  <- run("upstream minfi::detectionP",      minfi::detectionP(rgSet))
detP_ser <- run("fork (serial)",                   detectionP.local(rgSet, BPPARAM = SerialParam()))
detP_par <- run("fork (MulticoreParam(N))",        detectionP.local(rgSet, BPPARAM = MulticoreParam(workers = NCORES)))

# Equivalence sanity
stopifnot(identical(detP_up, detP_ser),
          identical(detP_up, detP_par))
cat("\nPASS: all three produce identical output\n")
