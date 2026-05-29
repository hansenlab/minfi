# SPDX-FileCopyrightText: Local development utility, not part of the minfi package
# SPDX-License-Identifier: Artistic-2.0
#
# Validates two of the "big-win" pipeline optimisations:
#   (a) collapsed probe filtering (one combined mask vs three sequential subsets)
#   (b) vectorised M-value conversion (matrix arithmetic vs data.frame(lapply()))
#
# Uses a real MethylSet built from N symlinked-fabricated IDATs so the input
# distribution and dimensions match what the real script sees.

suppressPackageStartupMessages({
    library(minfi)
    library(minfiData)
    library(BiocParallel)
    library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
})

args <- commandArgs(trailingOnly = TRUE)
N <- if (length(args) >= 1) as.integer(args[1]) else 30L
cat(sprintf("Pipeline benchmark: N = %d samples\n", N))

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

cat("Building RGSet + MethylSet + detP from fabricated IDATs ...\n")
# Use the modified read.metharray (sourced locally) so the BPPARAM-aware
# version is exercised; the released minfi package in this image still has
# the serial-only signature.
local_env <- new.env(parent = asNamespace("minfi"))
sys.source("R/zzz.R",       envir = local_env)
    sys.source("R/read.meth.R", envir = local_env)
rgSet <- local_env$read.metharray(fabricated, verbose = FALSE,
                                  BPPARAM = MulticoreParam(workers = 4))
detP <- detectionP(rgSet)
mSetSq <- preprocessRaw(rgSet)
rm(rgSet); gc(verbose = FALSE)
detP <- detP[match(featureNames(mSetSq), rownames(detP)), ]
cat(sprintf("  mSetSq dims: %d probes x %d samples\n",
            nrow(mSetSq), ncol(mSetSq)))

# Fabricate a "cross-reactive probes" list similar in size to the 450k
# nonspecific-probes CSV the real script uses.
annotFile <- getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)
sex_probes <- annotFile$Name[annotFile$chr %in% c("chrX", "chrY")]
set.seed(1L)
xreact_targets <- sample(featureNames(mSetSq), 30000L)

time_it <- function(label, expr) {
    gc(full = TRUE, verbose = FALSE)
    t <- system.time(val <- expr)
    cat(sprintf("  %-32s elapsed=%6.2fs  user=%5.2fs  sys=%5.2fs\n",
                label, t[["elapsed"]], t[["user.self"]], t[["sys.self"]]))
    invisible(val)
}

cat("\n---- (a) probe filtering: 3-pass (old) vs 1-pass (new) ----\n")
old_filter <- function() {
    keep <- rowSums(detP < 0.01) == ncol(mSetSq)
    out <- mSetSq[keep, ]
    keep <- !(featureNames(out) %in% sex_probes)
    out <- out[keep, ]
    keep <- !(featureNames(out) %in% xreact_targets)
    out[keep, ]
}
new_filter <- function() {
    probes <- featureNames(mSetSq)
    keep <- (rowSums(detP < 0.01) == ncol(mSetSq)) &
        !(probes %in% sex_probes) &
        !(probes %in% xreact_targets)
    mSetSq[keep, ]
}
flt_old <- time_it("old (three sequential subsets)", old_filter())
flt_new <- time_it("new (one combined mask)",       new_filter())
stopifnot(identical(dim(flt_old), dim(flt_new)))
stopifnot(identical(featureNames(flt_old), featureNames(flt_new)))
stopifnot(identical(getMeth(flt_old), getMeth(flt_new)))
stopifnot(identical(getUnmeth(flt_old), getUnmeth(flt_new)))
cat("  PASS: filtered MethylSets are identical\n")

cat("\n---- (b) M-value conversion: data.frame(lapply()) vs vectorised ----\n")
# Stand in for normalised betas: synthesise a plausibly-shaped matrix the size
# of the filtered MethylSet so the timing reflects real downstream cost.
n_probes <- nrow(flt_new); n_samples <- ncol(flt_new)
set.seed(2L)
betas_mat <- matrix(runif(n_probes * n_samples, 0.01, 0.99),
                    nrow = n_probes, ncol = n_samples,
                    dimnames = list(featureNames(flt_new), colnames(flt_new)))
cat(sprintf("  betas matrix: %d x %d\n", n_probes, n_samples))

old_mvalues <- function() {
    vals <- as.data.frame(betas_mat)            # data.frame() copy
    b2m_fun <- function(x) log2(x / (1 - x))
    m.values <- data.frame(lapply(vals, b2m_fun))
    rownames(m.values) <- rownames(vals)
    m.values
}
new_mvalues <- function() {
    m_mat <- log2(betas_mat / (1 - betas_mat))
    as.data.frame(m_mat)
}
m_old <- time_it("old (data.frame + lapply)", old_mvalues())
m_new <- time_it("new (vectorised matrix op)", new_mvalues())
stopifnot(identical(dim(m_old), dim(m_new)))
stopifnot(identical(rownames(m_old), rownames(m_new)))
stopifnot(all.equal(unname(as.matrix(m_old)), unname(as.matrix(m_new))))
cat("  PASS: M-value data.frames are numerically identical\n")
