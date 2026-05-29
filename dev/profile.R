# SPDX-FileCopyrightText: Local development utility, not part of the minfi package
# SPDX-License-Identifier: Artistic-2.0
suppressPackageStartupMessages({
    library(minfi); library(minfiData); library(BiocParallel)
    library(DelayedArray); library(illuminaio)
})

local_env <- new.env(parent = asNamespace("minfi"))
sys.source("R/zzz.R",       envir = local_env)
    sys.source("R/read.meth.R", envir = local_env)
read.metharray.new <- local_env$read.metharray

src_basenames <- sub("_Grn\\.idat$", "",
    list.files(system.file("extdata", package = "minfiData"),
               pattern = "_Grn\\.idat$", recursive = TRUE, full.names = TRUE))
source("dev/scratch_dir.R")
tmp <- .scratch_dir("prof_idats")
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
N <- 200L
fabricated <- character(N)
for (i in seq_len(N)) {
    s <- src_basenames[[((i - 1L) %% length(src_basenames)) + 1L]]
    d <- file.path(tmp, sprintf("sample_%06d", i))
    file.symlink(paste0(s, "_Grn.idat"), paste0(d, "_Grn.idat"))
    file.symlink(paste0(s, "_Red.idat"), paste0(d, "_Red.idat"))
    fabricated[i] <- d
}

time_phase <- function(label, expr) {
    t <- system.time(val <- expr)
    cat(sprintf("  %-30s elapsed=%6.2fs  user=%6.2fs\n",
                label, t[["elapsed"]], t[["user.self"]] + t[["user.child"]]))
    invisible(val)
}

profile_run <- function(bp, label) {
    cat("=== ", label, " ===\n")
    files <- fabricated
    g_files <- paste0(files, "_Grn.idat"); names(g_files) <- basename(files)
    r_files <- paste0(files, "_Red.idat"); names(r_files) <- basename(files)

    read_one <- function(g_file, r_file) {
        gQ <- readIDAT(g_file)[["Quants"]]
        rQ <- readIDAT(r_file)[["Quants"]]
        list(addr = rownames(gQ), gMean = gQ[, "Mean"], rMean = rQ[, "Mean"])
    }

    sampleData <- time_phase("bpmapply (IDAT read)",
        bpmapply(read_one, g_files, r_files, SIMPLIFY = FALSE,
                 USE.NAMES = TRUE, BPPARAM = bp))

    time_phase("addr identical check", {
        ref <- sampleData[[1L]]$addr
        all(vapply(sampleData[-1L], function(s) identical(s$addr, ref),
                   logical(1L)))
    })

    n <- length(sampleData[[1L]]$addr); k <- length(sampleData)
    time_phase("pull gMean -> matrix", {
        m <- matrix(integer(1L), nrow = n, ncol = k)
        storage.mode(m) <- storage.mode(sampleData[[1L]]$gMean)
        for (j in seq_len(k)) {
            m[, j] <- sampleData[[j]]$gMean
            sampleData[[j]]$gMean <- NULL
        }
        m
    })
    time_phase("pull rMean -> matrix", {
        m <- matrix(integer(1L), nrow = n, ncol = k)
        storage.mode(m) <- storage.mode(sampleData[[1L]]$rMean)
        for (j in seq_len(k)) {
            m[, j] <- sampleData[[j]]$rMean
            sampleData[[j]]$rMean <- NULL
        }
        m
    })
    cat("\n")
}

profile_run(SerialParam(), "Serial")
profile_run(MulticoreParam(workers = 8), "MulticoreParam(8)")
unlink(tmp, recursive = TRUE)
