# SPDX-FileCopyrightText: Local development utility, not part of the minfi package
# SPDX-License-Identifier: Artistic-2.0
suppressPackageStartupMessages({
    library(minfi)
    library(minfiData)
    library(BiocParallel)
    library(DelayedArray)
    library(illuminaio)
})

# Source the local R/read.meth.R into a dedicated environment whose parent is
# the minfi namespace; this lets the file resolve unexported helpers
# (.guessArrayTypes, etc.) without rebuilding the package.
local_env <- new.env(parent = asNamespace("minfi"))
sys.source("R/zzz.R",       envir = local_env)
    sys.source("R/read.meth.R", envir = local_env)
read.metharray <- local_env$read.metharray

baseDir <- system.file("extdata", package = "minfiData")
files <- list.files(baseDir, pattern = "_Grn\\.idat$", recursive = TRUE,
                    full.names = TRUE)
basenames <- sub("_Grn\\.idat$", "", files)
cat("Number of samples:", length(basenames), "\n")

rg_new <- read.metharray(basenames, verbose = TRUE)
cat("Optimized rg dims:", dim(rg_new), "\n")
cat("Annotation:", rg_new@annotation, "\n")

# Compare to the installed (original) read.metharray
rg_ref <- minfi::read.metharray(basenames, verbose = FALSE)
cat("Reference rg dims:", dim(rg_ref), "\n")

stopifnot(identical(dim(rg_new), dim(rg_ref)))
stopifnot(identical(rownames(rg_new), rownames(rg_ref)))
stopifnot(identical(colnames(rg_new), colnames(rg_ref)))
stopifnot(identical(getGreen(rg_new), getGreen(rg_ref)))
stopifnot(identical(getRed(rg_new),   getRed(rg_ref)))
stopifnot(identical(rg_new@annotation, rg_ref@annotation))
cat("PASS: optimized output matches reference on all checked fields\n")

# Smoke-test extended path
rge_new <- read.metharray(basenames, extended = TRUE)
rge_ref <- minfi::read.metharray(basenames, extended = TRUE)
stopifnot(identical(getGreen(rge_new), getGreen(rge_ref)))
stopifnot(identical(getRed(rge_new),   getRed(rge_ref)))
stopifnot(identical(assay(rge_new, "GreenSD"), assay(rge_ref, "GreenSD")))
stopifnot(identical(assay(rge_new, "RedSD"),   assay(rge_ref, "RedSD")))
stopifnot(identical(assay(rge_new, "NBeads"),  assay(rge_ref, "NBeads")))
cat("PASS: extended output matches reference\n")
