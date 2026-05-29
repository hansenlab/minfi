# SPDX-FileCopyrightText: Local development utility, not part of the minfi package
# SPDX-License-Identifier: Artistic-2.0
#
# Quick demonstration of the three verbose levels: 0 = silent, 1 = phase
# summaries + per-sample worker lines, 2 = adds master-side progress lines
# every chunk. Run with `Rscript dev/verbose_demo.R` to see exactly what
# each level prints.

suppressPackageStartupMessages({
    library(minfi); library(minfiData)
    library(BiocParallel); library(DelayedArray); library(illuminaio)
    library(bigmelon); library(gdsfmt)
})

local_env <- new.env(parent = asNamespace("minfi"))
sys.source("R/zzz.R",                 envir = local_env)
sys.source("R/read.meth.R",           envir = local_env)
sys.source("R/read.meth.streaming.R", envir = local_env)
read.metharray <- local_env$read.metharray
process.metharray <- local_env$process.metharray

source("dev/scratch_dir.R")
tmp <- .scratch_dir("verbose_idats")
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
src_basenames <- sub("_Grn\\.idat$", "",
    list.files(system.file("extdata", package = "minfiData"),
               pattern = "_Grn\\.idat$", recursive = TRUE, full.names = TRUE))
N <- 24L
fabricated <- character(N)
for (i in seq_len(N)) {
    s <- src_basenames[[((i - 1L) %% length(src_basenames)) + 1L]]
    d <- file.path(tmp, sprintf("sample_%06d", i))
    file.symlink(paste0(s, "_Grn.idat"), paste0(d, "_Grn.idat"))
    file.symlink(paste0(s, "_Red.idat"), paste0(d, "_Red.idat"))
    fabricated[i] <- d
}

show_level <- function(v) {
    cat(sprintf("\n========== process.metharray(..., verbose = %d) ==========\n",
                v))
    gds_path <- file.path(tmp, sprintf("vlevel_%d.gds", v))
    invisible(process.metharray(
        fabricated, gds_path = gds_path, verbose = v,
        BPPARAM = MulticoreParam(workers = 4)))
}
show_level(0L)
show_level(1L)
show_level(2L)
