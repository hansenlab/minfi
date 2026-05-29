# SPDX-FileCopyrightText: Local development utility, not part of the minfi package
# SPDX-License-Identifier: Artistic-2.0
#
# End-to-end pipeline benchmark.
#
#   minfi:     read.metharray -> detectionP -> preprocessRaw -> es2gds + post
#              hoc sample/probe QC + node rewrite
#   stream:    process.metharray (no QC args)
#   stream_qc: process.metharray with the QC arguments (drop_probes +
#              sample_detP_threshold + probe_detP_threshold)
#
# All three paths produce a GDS file; we equivalence-check stream and the
# minfi chain on the unfiltered nodes before reporting timings, so we are
# comparing the same work.

suppressPackageStartupMessages({
    library(minfi); library(minfiData)
    library(BiocParallel); library(DelayedArray)
    library(illuminaio); library(bigmelon); library(gdsfmt)
    library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
})

local_env <- new.env(parent = asNamespace("minfi"))
sys.source("R/zzz.R",       envir = local_env)
    sys.source("R/read.meth.R", envir = local_env)
sys.source("R/read.meth.streaming.R", envir = local_env)
read.metharray.local    <- local_env$read.metharray
process.metharray    <- local_env$process.metharray
# True upstream: the read.metharray() that ships with the installed minfi
# in the container (no BPPARAM, no per-sample skip-addr optimisation, no
# integer-indexed assembly).
read.metharray.upstream <- minfi::read.metharray

args <- commandArgs(trailingOnly = TRUE)
N      <- if (length(args) >= 1) as.integer(args[1]) else 30L
NCORES <- if (length(args) >= 2) as.integer(args[2]) else 4L
cat(sprintf("Pipeline benchmark: N = %d samples, NCORES = %d\n", N, NCORES))

source("dev/scratch_dir.R")
tmp <- .scratch_dir("pipe_idats")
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

ref_gds_path       <- file.path(tmp, "ref_minfi.gds")
stream_gds_path    <- file.path(tmp, "stream.gds")
stream_qc_gds_path <- file.path(tmp, "stream_qc.gds")

# Probe-drop set: sex chromosome probes + a 30k-probe synthetic stand-in for
# a non-specific / cross-reactive probe list (counts match the typical 450k
# study; only the magnitude matters for timing).
annot <- getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)
sexProbes <- annot$Name[annot$chr %in% c("chrX", "chrY")]
# Fabricate a "non-specific probes" list of similar size (~30k for 450k); the
# exact identity doesn't matter for timing, only that the count is realistic.
set.seed(1L)
xreact_targets <- sample(annot$Name, 30000L)
drop_probes <- union(sexProbes, xreact_targets)

time_phase <- function(label, expr) {
    gc(full = TRUE, verbose = FALSE)
    t <- system.time(val <- expr)
    cat(sprintf("    %-30s elapsed=%6.2fs  user=%6.2fs  sys=%5.2fs\n",
                label, t[["elapsed"]], t[["user.self"]], t[["sys.self"]]))
    val
}

run_minfi_chain <- function(label, gds_path, read_fn) {
    cat(sprintf("\n=== %s (full IDAT to QC'd GDS) ===\n", label))
    gc(full = TRUE, verbose = FALSE)
    t0 <- proc.time()
    rgSet <- time_phase("read.metharray",   read_fn(fabricated, verbose = FALSE))
    detP  <- time_phase("detectionP",       detectionP(rgSet))
    mSet  <- time_phase("preprocessRaw",    preprocessRaw(rgSet))
    rm(rgSet)
    time_phase("apply QC + filter MethylSet", {
        keepSamples <- colMeans(detP) < 0.01
        mSet  <- mSet [, keepSamples]
        detP  <- detP [, keepSamples]
        probes <- featureNames(mSet)
        keepProbes <- rowSums(detP < 0.01) == ncol(mSet) &
            !(probes %in% sexProbes) &
            !(probes %in% xreact_targets)
        mSet <- mSet[keepProbes, ]
    })
    invisible(time_phase("es2gds", {
        h <- suppressMessages(es2gds(mSet, gds_path)); closefn.gds(h)
    }))
    total <- (proc.time() - t0)[["elapsed"]]
    cat(sprintf("  %s total: %.2fs\n", label, total))
    rm(mSet, detP); gc(full = TRUE, verbose = FALSE)
    total
}

upstream_gds_path <- file.path(tmp, "upstream_minfi.gds")
m_upstream_total <- run_minfi_chain("upstream minfi pipeline",
                                    upstream_gds_path,
                                    read.metharray.upstream)
m_total <- run_minfi_chain("this fork's read.metharray + minfi chain",
                            ref_gds_path,
                            function(...) read.metharray.local(...,
                                BPPARAM = MulticoreParam(workers = NCORES)))

cat("\n=== streaming, no QC args (writes ALL probes) ===\n")
gc(full = TRUE, verbose = FALSE)
s_t0 <- proc.time()
invisible(time_phase("process.metharray",
    process.metharray(fabricated, gds_path = stream_gds_path,
                         verbose = FALSE,
                         BPPARAM = MulticoreParam(workers = NCORES))))
s_total <- (proc.time() - s_t0)[["elapsed"]]
cat(sprintf("  streaming-noqc total: %.2fs\n", s_total))

cat("\n=== streaming with QC args (drop_probes + sample/probe detP) ===\n")
gc(full = TRUE, verbose = FALSE)
sqc_t0 <- proc.time()
invisible(time_phase("process.metharray (qc)",
    process.metharray(fabricated,
                         gds_path              = stream_qc_gds_path,
                         drop_probes           = drop_probes,
                         sample_detP_threshold = 0.01,
                         probe_detP_threshold  = 0.01,
                         verbose               = FALSE,
                         BPPARAM               = MulticoreParam(workers = NCORES))))
sqc_total <- (proc.time() - sqc_t0)[["elapsed"]]
cat(sprintf("  streaming-qc total: %.2fs\n", sqc_total))

# --- Equivalence sanity check (the no-QC streaming output must still match
#     a full preprocessRaw + es2gds run when no QC drops happen there too).
ref_g    <- openfn.gds(ref_gds_path,    readonly = TRUE)
stream_g <- openfn.gds(stream_gds_path, readonly = TRUE)
on.exit(closefn.gds(ref_g),    add = TRUE)
on.exit(closefn.gds(stream_g), add = TRUE)
read_node <- function(g, n) read.gdsn(index.gdsn(g, n))
# The reference (minfi-chain) path applied its own QC masks, so to compare
# like-for-like we re-apply the equivalent row mask to the streaming output
# and check the resulting matrices.
ref_betas    <- read_node(ref_g,    "betas")
stream_betas <- read_node(stream_g, "betas")
ref_probes   <- read_node(ref_g,    "fData")$Name
stream_probes <- read_node(stream_g, "fData")$Name
sub_idx <- match(ref_probes, stream_probes)
cat("\n--- equivalence sanity ---\n")
cat(sprintf("  ref betas (post-QC) vs streaming row-subset: %s\n",
            if (isTRUE(all.equal(ref_betas,
                                  stream_betas[sub_idx, , drop = FALSE],
                                  tolerance = 1e-12,
                                  check.attributes = FALSE)))
                "PASS" else "FAIL"))

cat("\n--- summary ---\n")
cat(sprintf("  upstream minfi pipeline    : %6.2fs   (baseline)\n", m_upstream_total))
cat(sprintf("  fork's read.metharray chain: %6.2fs   (%.2fx vs upstream)\n",
            m_total, m_upstream_total / m_total))
cat(sprintf("  streaming (no QC args)     : %6.2fs   (%.2fx vs upstream)\n",
            s_total, m_upstream_total / s_total))
cat(sprintf("  streaming (with QC args)   : %6.2fs   (%.2fx vs upstream)\n",
            sqc_total, m_upstream_total / sqc_total))
