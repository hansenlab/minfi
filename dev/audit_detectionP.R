# SPDX-FileCopyrightText: Local development utility, not part of the minfi package
# SPDX-License-Identifier: Artistic-2.0
#
# Audit for the parallelised detectionP() matrix method.
#
# Checks, on both 450k and EPIC reference cohorts:
#   1. SerialParam output is identical() to the installed upstream
#      minfi::detectionP (byte-identical numeric matrix + same dimnames).
#   2. MulticoreParam output is identical() to the SerialParam output
#      (no parallelism-induced numerical drift).
#   3. The integer-indexed worker doesn't shift rows: every row sum is
#      bit-exact between serial and parallel.
#   4. NA pattern matches (any positions NA in upstream are NA here too
#      and vice versa).

suppressPackageStartupMessages({
    library(minfi); library(minfiData); library(minfiDataEPIC)
    library(BiocParallel); library(DelayedArray)
    library(illuminaio)
})

local_env <- new.env(parent = asNamespace("minfi"))
sys.source("R/zzz.R",          envir = local_env)
sys.source("R/read.meth.R",    envir = local_env)
sys.source("R/detectionP.R",   envir = local_env)
read.metharray.local <- local_env$read.metharray
detectionP.local     <- local_env$detectionP

source("dev/scratch_dir.R")

all_failures <- character(0)
expect <- function(label, cond) {
    cat(sprintf("    %-58s %s\n", label, if (isTRUE(cond)) "PASS" else "FAIL"))
    if (!isTRUE(cond)) all_failures <<- c(all_failures, label)
}

run_audit_for_array <- function(arrayLabel, src_dir, sample_count = 12L) {
    cat(sprintf("\n=================  %s  =================\n", arrayLabel))

    src_basenames <- sub("_Grn\\.idat$", "",
        list.files(src_dir, pattern = "_Grn\\.idat$",
                   recursive = TRUE, full.names = TRUE))
    tmp <- .scratch_dir(sprintf("dp_%s", tolower(arrayLabel)))
    on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
    fabricated <- character(sample_count)
    for (i in seq_len(sample_count)) {
        s <- src_basenames[[((i - 1L) %% length(src_basenames)) + 1L]]
        d <- file.path(tmp, sprintf("sample_%06d", i))
        file.symlink(paste0(s, "_Grn.idat"), paste0(d, "_Grn.idat"))
        file.symlink(paste0(s, "_Red.idat"), paste0(d, "_Red.idat"))
        fabricated[i] <- d
    }
    rgSet <- read.metharray.local(fabricated, verbose = 0L)

    cat("  computing detP three ways: upstream / fork serial / fork parallel\n")
    detP_upstream <- minfi::detectionP(rgSet)
    detP_serial   <- detectionP.local(rgSet, BPPARAM = SerialParam())
    detP_parallel <- detectionP.local(rgSet,
                                      BPPARAM = MulticoreParam(workers = 2))

    cat("  --- output equivalence ---\n")
    expect("fork serial identical to upstream",
           identical(detP_upstream, detP_serial))
    expect("fork parallel identical to upstream",
           identical(detP_upstream, detP_parallel))
    expect("fork serial identical to fork parallel",
           identical(detP_serial, detP_parallel))

    cat("  --- structural invariants ---\n")
    expect("output dimensions match",
           identical(dim(detP_upstream), dim(detP_serial)) &&
           identical(dim(detP_upstream), dim(detP_parallel)))
    expect("rownames match",
           identical(rownames(detP_upstream), rownames(detP_serial)) &&
           identical(rownames(detP_upstream), rownames(detP_parallel)))
    expect("colnames match",
           identical(colnames(detP_upstream), colnames(detP_serial)) &&
           identical(colnames(detP_upstream), colnames(detP_parallel)))
    expect("storage mode is double",
           identical(storage.mode(detP_serial),  "double") &&
           identical(storage.mode(detP_parallel), "double"))

    cat("  --- NA pattern + row sums ---\n")
    # NA pattern (bit-equal positions of NA values; any drift would indicate
    # the integer-index assembly missed/over-filled some rows).
    expect("NA pattern matches upstream",
           identical(is.na(detP_upstream), is.na(detP_serial)) &&
           identical(is.na(detP_upstream), is.na(detP_parallel)))
    # Bit-equal row sums (catches off-by-one row alignment that survives
    # the dimnames check).
    rs_up   <- rowSums(detP_upstream, na.rm = TRUE)
    rs_ser  <- rowSums(detP_serial,   na.rm = TRUE)
    rs_par  <- rowSums(detP_parallel, na.rm = TRUE)
    expect("row sums bit-equal across all three",
           identical(rs_up, rs_ser) && identical(rs_up, rs_par))
}

run_audit_for_array("450k", system.file("extdata", package = "minfiData"))
run_audit_for_array("EPIC", system.file("extdata", package = "minfiDataEPIC"),
                    sample_count = 6L)

cat("\n")
if (length(all_failures) == 0L) {
    cat("ALL DETECTIONP AUDIT CHECKS PASSED (both arrays, serial + parallel)\n")
} else {
    cat(sprintf("FAILURES (%d):\n", length(all_failures)))
    for (f in all_failures) cat("  - ", f, "\n", sep = "")
    quit(status = 1L)
}
