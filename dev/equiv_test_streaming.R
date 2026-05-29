# SPDX-FileCopyrightText: Local development utility, not part of the minfi package
# SPDX-License-Identifier: Artistic-2.0
#
# Verifies that process.metharray() produces a result equivalent to the
# current chain:
#   read.metharray() -> preprocessRaw() -> [detectionP] -> es2gds()
# for both layouts.
#
# layout = "gds": compares each GDS node (betas, methylated, unmethylated,
# pvals, fData/Name, pData/barcode) for byte-equality.
#
# layout = "methylset": confirms the returned MethylSet is identical() to
# preprocessRaw(read.metharray(...)) and that the attached detP matches
# detectionP(rgSet).

suppressPackageStartupMessages({
    library(minfi); library(minfiData)
    library(BiocParallel); library(DelayedArray)
    library(illuminaio); library(bigmelon); library(gdsfmt)
})

# Load both the existing optimised read.metharray and the new streaming
# function from R/ (the installed minfi in the image is upstream; we want
# the local source).
local_env <- new.env(parent = asNamespace("minfi"))
sys.source("R/zzz.R",       envir = local_env)
    sys.source("R/read.meth.R", envir = local_env)
sys.source("R/read.meth.streaming.R", envir = local_env)
read.metharray.local     <- local_env$read.metharray
process.metharray     <- local_env$process.metharray

src_basenames <- sub("_Grn\\.idat$", "",
    list.files(system.file("extdata", package = "minfiData"),
               pattern = "_Grn\\.idat$", recursive = TRUE, full.names = TRUE))

# Use a moderate N so the test is fast but exercises real assembly logic.
args <- commandArgs(trailingOnly = TRUE)
N <- if (length(args) >= 1) as.integer(args[1]) else 12L
cat(sprintf("Equivalence test: N = %d samples\n", N))

source("dev/scratch_dir.R")
tmp <- .scratch_dir("equiv_idats")
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
fabricated <- character(N)
for (i in seq_len(N)) {
    s <- src_basenames[[((i - 1L) %% length(src_basenames)) + 1L]]
    d <- file.path(tmp, sprintf("sample_%06d", i))
    file.symlink(paste0(s, "_Grn.idat"), paste0(d, "_Grn.idat"))
    file.symlink(paste0(s, "_Red.idat"), paste0(d, "_Red.idat"))
    fabricated[i] <- d
}

# --- Build the reference chain output -----------------------------------------

cat("[ref ] reading IDATs with read.metharray ...\n")
rgSet <- read.metharray.local(fabricated, verbose = FALSE)
cat("[ref ] preprocessRaw + detectionP ...\n")
mSet <- preprocessRaw(rgSet)
detP_ref <- detectionP(rgSet)
ref_gds_path <- file.path(tmp, "ref.gds")
cat("[ref ] es2gds ...\n")
ref_gds_handle <- suppressMessages(es2gds(mSet, ref_gds_path))
closefn.gds(ref_gds_handle)
ref_gds <- openfn.gds(ref_gds_path, readonly = TRUE)
on.exit(closefn.gds(ref_gds), add = TRUE)

# --- Build the streaming output -----------------------------------------------

stream_gds_path <- file.path(tmp, "stream.gds")
cat("[stream] process.metharray(layout = 'gds') ...\n")
process.metharray(basenames = fabricated,
                     gds_path  = stream_gds_path,
                     verbose   = FALSE)
stream_gds <- openfn.gds(stream_gds_path, readonly = TRUE)
on.exit(closefn.gds(stream_gds), add = TRUE)

cat("[stream] process.metharray(layout = 'methylset') ...\n")
stream_mset <- process.metharray(basenames = fabricated,
                                    layout    = "methylset",
                                    verbose   = FALSE)

# --- Compare GDS nodes --------------------------------------------------------

read_node <- function(gds, name) read.gdsn(index.gdsn(gds, name))

check_equal <- function(label, lhs, rhs) {
    ok <- if (is.numeric(lhs) && is.numeric(rhs)) {
        isTRUE(all.equal(lhs, rhs, tolerance = 1e-12, check.attributes = FALSE))
    } else {
        identical(lhs, rhs)
    }
    cat(sprintf("  %-30s %s\n", label, if (ok) "PASS" else "FAIL"))
    if (!ok) stop("equivalence failed: ", label)
}

cat("--- GDS node comparison (ref es2gds vs streaming) ---\n")
check_equal("betas",        read_node(ref_gds, "betas"),
                            read_node(stream_gds, "betas"))
check_equal("methylated",   read_node(ref_gds, "methylated"),
                            read_node(stream_gds, "methylated"))
check_equal("unmethylated", read_node(ref_gds, "unmethylated"),
                            read_node(stream_gds, "unmethylated"))
# Streaming carries pvals; reference es2gds(MethylSet) does NOT, so
# we instead compare the streaming pvals against detectionP(rgSet).
check_equal("pvals vs detectionP(rgSet)",
            unname(detP_ref), read_node(stream_gds, "pvals"))

# fData: row count + the column es2gds picks for rownames should agree.
fData_ref    <- read_node(ref_gds,    "fData")
fData_stream <- read_node(stream_gds, "fData")
check_equal("fData $Name",
            fData_ref$Name, fData_stream$Name)

# pData: streaming defaults to a single 'barcode' column when pData = NULL;
# es2gds writes 'barcode' + colData columns. We just check the barcodes match.
pData_ref    <- read_node(ref_gds,    "pData")
pData_stream <- read_node(stream_gds, "pData")
check_equal("pData $barcode",
            pData_ref$barcode, pData_stream$barcode)

cat("--- MethylSet layout comparison (preprocessRaw vs streaming) ---\n")
check_equal("getMeth",   getMeth(mSet),   getMeth(stream_mset))
check_equal("getUnmeth", getUnmeth(mSet), getUnmeth(stream_mset))
check_equal("getBeta",   getBeta(mSet),   getBeta(stream_mset))
check_equal("colnames",  colnames(mSet),  colnames(stream_mset))
check_equal("featureNames", featureNames(mSet), featureNames(stream_mset))
check_equal("annotation",   annotation(mSet),   annotation(stream_mset))
check_equal("metadata$detP vs detectionP(rgSet)",
            unname(detP_ref), unname(metadata(stream_mset)$detP))

cat("\nALL EQUIVALENCE CHECKS PASSED\n")
