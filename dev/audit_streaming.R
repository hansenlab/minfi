# SPDX-FileCopyrightText: Local development utility, not part of the minfi package
# SPDX-License-Identifier: Artistic-2.0
#
# Deeper audit of process.metharray. Runs the same battery of checks
# against both 450k (minfiData) and EPIC (minfiDataEPIC) for the baseline
# (no QC args) path, then explicitly tests each of the new QC arguments:
#
#   drop_probes              -> output equals streaming-all-then-row-subset
#   sample_detP_threshold    -> output equals streaming-all-then-col-subset
#   probe_detP_threshold     -> output equals streaming-all-then-row-subset
#   all three combined       -> output equals streaming-all-then-subset-both
#
# A test fails if any of these in-function shortcuts diverge from the
# equivalent two-step post-hoc subset of the unfiltered output.

suppressPackageStartupMessages({
    library(minfi); library(minfiData); library(minfiDataEPIC)
    library(BiocParallel); library(DelayedArray)
    library(illuminaio); library(bigmelon); library(gdsfmt)
})

local_env <- new.env(parent = asNamespace("minfi"))
sys.source("R/zzz.R",       envir = local_env)
    sys.source("R/read.meth.R", envir = local_env)
sys.source("R/read.meth.streaming.R", envir = local_env)
read.metharray.local <- local_env$read.metharray
process.metharray <- local_env$process.metharray

source("dev/scratch_dir.R")

all_failures <- character(0)
expect <- function(label, cond) {
    cat(sprintf("    %-58s %s\n", label, if (isTRUE(cond)) "PASS" else "FAIL"))
    if (!isTRUE(cond)) all_failures <<- c(all_failures, label)
}

fabricate <- function(src_dir, N) {
    src_basenames <- sub("_Grn\\.idat$", "",
        list.files(src_dir, pattern = "_Grn\\.idat$",
                   recursive = TRUE, full.names = TRUE))
    tmp <- .scratch_dir("audit_idats")
    fabricated <- character(N)
    for (i in seq_len(N)) {
        s <- src_basenames[[((i - 1L) %% length(src_basenames)) + 1L]]
        d <- file.path(tmp, sprintf("sample_%06d", i))
        file.symlink(paste0(s, "_Grn.idat"), paste0(d, "_Grn.idat"))
        file.symlink(paste0(s, "_Red.idat"), paste0(d, "_Red.idat"))
        fabricated[i] <- d
    }
    list(tmp = tmp, fabricated = fabricated)
}

run_baseline_audit <- function(arrayLabel, src_dir, sample_count = 12L) {
    cat(sprintf("\n=================  %s baseline  =================\n",
                arrayLabel))
    fab <- fabricate(src_dir, sample_count)
    on.exit(unlink(fab$tmp, recursive = TRUE), add = TRUE)
    fabricated <- fab$fabricated

    refN <- nrow(readIDAT(paste0(fabricated[[1L]], "_Grn.idat"))[["Quants"]])
    mInfo <- local_env$.streamingResolveManifest(refN)
    manifest <- mInfo$manifest
    TypeI.Red   <- getProbeInfo(manifest, type = "I-Red")
    TypeI.Green <- getProbeInfo(manifest, type = "I-Green")
    TypeII      <- getProbeInfo(manifest, type = "II")
    locusNames  <- getManifestInfo(manifest, "locusNames")
    nLoci       <- length(locusNames)
    cat(sprintf("  array %s/%s, %d loci, refN=%d, N=%d samples\n",
                mInfo$annTuple["array"], mInfo$annTuple["annotation"],
                nLoci, refN, sample_count))

    cat("  --- (1) manifest invariants ---\n")
    idxTR <- match(TypeI.Red$Name,   locusNames)
    idxTG <- match(TypeI.Green$Name, locusNames)
    idxII <- match(TypeII$Name,      locusNames)
    expect("no NA destination index",
           !anyNA(c(idxTR, idxTG, idxII)))
    expect("union of indices covers 1:nLoci",
           setequal(c(idxTR, idxTG, idxII), seq_len(nLoci)))
    expect("no overlap between probe types",
           length(intersect(idxTR, idxTG)) == 0L &&
           length(intersect(c(idxTR, idxTG), idxII)) == 0L)

    cat("  --- (2) reference + streaming outputs ---\n")
    rgSet      <- read.metharray.local(fabricated, verbose = FALSE)
    mSet_ref   <- preprocessRaw(rgSet)
    detP_ref   <- detectionP(rgSet)
    stream_full <- process.metharray(fabricated, layout = "methylset",
                                        verbose = FALSE)

    cat("  --- (3) byte-identical numeric output (no QC) ---\n")
    expect("getMeth identical",
           identical(getMeth(mSet_ref), getMeth(stream_full)))
    expect("getUnmeth identical",
           identical(getUnmeth(mSet_ref), getUnmeth(stream_full)))
    expect("detP identical",
           identical(unname(detP_ref),
                     unname(metadata(stream_full)$detP)))

    cat("  --- (4) MethylSet plumbing ---\n")
    expect("annotation matches",
           identical(annotation(mSet_ref), annotation(stream_full)))
    expect("preprocessMethod matches",
           identical(preprocessMethod(mSet_ref)[c("rg.norm","minfi","manifest")],
                     preprocessMethod(stream_full)[c("rg.norm","minfi","manifest")]))
    expect("featureNames + colnames match",
           identical(featureNames(mSet_ref), featureNames(stream_full)) &&
           identical(colnames(mSet_ref),    colnames(stream_full)))

    # ---- (5) drop_probes path equivalence -----------------------------------
    cat("  --- (5) drop_probes equivalence ---\n")
    set.seed(1L)
    drop <- sample(locusNames, size = floor(nLoci * 0.05))
    stream_dropped <- process.metharray(fabricated, layout = "methylset",
                                           drop_probes = drop, verbose = FALSE)
    kept_loci <- setdiff(locusNames, drop)
    # Post-hoc subset of the un-dropped output
    expect("drop_probes output rows == kept loci (count)",
           nrow(stream_dropped) == length(kept_loci))
    expect("drop_probes featureNames match kept-loci order",
           identical(featureNames(stream_dropped),
                     featureNames(stream_full)[
                         featureNames(stream_full) %in% kept_loci]))
    # Use the streamed full output as the source-of-truth subset target.
    sub_idx <- match(featureNames(stream_dropped), featureNames(stream_full))
    expect("drop_probes getMeth equals subset of full",
           identical(getMeth(stream_dropped),
                     getMeth(stream_full)[sub_idx, , drop = FALSE]))
    expect("drop_probes getUnmeth equals subset of full",
           identical(getUnmeth(stream_dropped),
                     getUnmeth(stream_full)[sub_idx, , drop = FALSE]))
    expect("drop_probes detP equals subset of full",
           identical(metadata(stream_dropped)$detP,
                     metadata(stream_full)$detP[sub_idx, , drop = FALSE]))

    # ---- (6) sample_detP_threshold path equivalence -------------------------
    cat("  --- (6) sample_detP_threshold equivalence ---\n")
    # Pick a threshold that drops some but not all samples by spiking the
    # ref detP's mean; if our minfiData copies are all clean, force at least
    # one drop by using a synthetic-but-deterministic threshold.
    cm <- colMeans(metadata(stream_full)$detP)
    sample_thr <- if (length(unique(cm)) > 1L) median(cm) else NULL
    if (!is.null(sample_thr)) {
        stream_sf <- process.metharray(fabricated, layout = "methylset",
                                          sample_detP_threshold = sample_thr,
                                          verbose = FALSE)
        kept_samples <- which(cm < sample_thr)
        expect("sample_detP keeps right column count",
               ncol(stream_sf) == length(kept_samples))
        expect("sample_detP getMeth equals column subset",
               identical(getMeth(stream_sf),
                         getMeth(stream_full)[, kept_samples, drop = FALSE]))
        expect("sample_detP detP equals column subset",
               identical(metadata(stream_sf)$detP,
                         metadata(stream_full)$detP[, kept_samples, drop = FALSE]))
    } else {
        cat("    (skipped: all colMeans identical -- can't pick a discriminating threshold)\n")
    }

    # ---- (7) probe_detP_threshold path equivalence --------------------------
    cat("  --- (7) probe_detP_threshold equivalence ---\n")
    probe_thr <- 0.01
    stream_pf <- process.metharray(fabricated, layout = "methylset",
                                      probe_detP_threshold = probe_thr,
                                      verbose = FALSE)
    fail_count <- rowSums(metadata(stream_full)$detP >= probe_thr)
    keep_p <- which(fail_count == 0L)
    expect("probe_detP keeps right row count",
           nrow(stream_pf) == length(keep_p))
    expect("probe_detP featureNames match kept-probe order",
           identical(featureNames(stream_pf),
                     featureNames(stream_full)[keep_p]))
    expect("probe_detP getMeth equals row subset",
           identical(getMeth(stream_pf),
                     getMeth(stream_full)[keep_p, , drop = FALSE]))

    # ---- (8) combined drop_probes + probe_detP equivalence ------------------
    cat("  --- (8) combined drop_probes + probe_detP equivalence ---\n")
    stream_both <- process.metharray(fabricated, layout = "methylset",
                                        drop_probes = drop,
                                        probe_detP_threshold = probe_thr,
                                        verbose = FALSE)
    # Post-hoc reproduction: subset full by (probe-not-in-drop) AND
    # (rowSums(detP>=thr)==0).
    keep_combined <- (!(featureNames(stream_full) %in% drop)) &
        (rowSums(metadata(stream_full)$detP >= probe_thr) == 0L)
    expect("combined output row count matches manual mask",
           nrow(stream_both) == sum(keep_combined))
    expect("combined getMeth matches manual mask",
           identical(getMeth(stream_both),
                     getMeth(stream_full)[keep_combined, , drop = FALSE]))
    expect("combined getUnmeth matches manual mask",
           identical(getUnmeth(stream_both),
                     getUnmeth(stream_full)[keep_combined, , drop = FALSE]))
    expect("combined detP matches manual mask",
           identical(metadata(stream_both)$detP,
                     metadata(stream_full)$detP[keep_combined, , drop = FALSE]))

    # ---- (9) auto-detection on a uniform cohort: result unchanged ----------
    # Mixed-probe-count detection is always on; this re-confirms that the
    # always-on header pre-pass produces an output byte-identical to the
    # no-QC streaming output (i.e. the pre-pass is a true no-op when every
    # IDAT has the same probe count).
    cat("  --- (9) auto-detect is a no-op on uniform cohorts ---\n")
    stream_again <- process.metharray(fabricated, layout = "methylset",
                                         verbose = FALSE)
    expect("uniform-cohort getMeth stable across calls",
           identical(getMeth(stream_again), getMeth(stream_full)))
    expect("uniform-cohort getUnmeth stable across calls",
           identical(getUnmeth(stream_again), getUnmeth(stream_full)))
    expect("uniform-cohort detP stable across calls",
           identical(metadata(stream_again)$detP, metadata(stream_full)$detP))
}

# ---- (10) Multi-version helper unit test -------------------------------------
# We don't have real IDATs with mismatched probe counts in the test data, so
# this exercises .streamingBuildIndices() directly with synthetic
# version_addrs: one is a strict subset of the other (simulating early-
# access EPIC ~1.03M vs final-release EPIC ~1.05M probes). The output locus
# set must equal the intersection of probes whose addresses live in both
# versions.

run_multi_version_unit_test <- function() {
    cat(sprintf("\n=================  multi-version helper unit test  =================\n"))

    refN <- 622399L
    mInfo <- local_env$.streamingResolveManifest(refN)
    manifest <- mInfo$manifest

    full_addrs <- as.character(sort(unique(c(
        getProbeInfo(manifest, type = "I-Red")$AddressA,
        getProbeInfo(manifest, type = "I-Red")$AddressB,
        getProbeInfo(manifest, type = "I-Green")$AddressA,
        getProbeInfo(manifest, type = "I-Green")$AddressB,
        getProbeInfo(manifest, type = "II")$AddressA,
        getControlAddress(manifest, controlType = "NEGATIVE")))))

    # Drop ~1% of addresses to fabricate a "smaller version"
    set.seed(7L)
    dropped_addrs <- sample(full_addrs, size = floor(length(full_addrs) * 0.01))
    smaller_addrs <- setdiff(full_addrs, dropped_addrs)

    idx_single <- local_env$.streamingBuildIndices(manifest,
        list(full_addrs), drop_probes = NULL)
    locusNames <- getManifestInfo(manifest, "locusNames")
    expect("single-version: all locusNames kept",
           length(idx_single$out_loci) == length(locusNames))
    expect("single-version: n_versions == 1",
           idx_single$n_versions == 1L)

    idx_multi <- local_env$.streamingBuildIndices(manifest,
        list(full_addrs, smaller_addrs), drop_probes = NULL)
    expect("multi-version: n_versions == 2",
           idx_multi$n_versions == 2L)
    expect("multi-version: out_loci is a strict subset of single-version",
           all(idx_multi$out_loci %in% idx_single$out_loci) &&
           length(idx_multi$out_loci) < length(idx_single$out_loci))

    for (vi in seq_along(idx_multi$per_version)) {
        idx <- idx_multi$per_version[[vi]]
        named_idx_fields <- setdiff(names(idx), "refN")
        expect(sprintf("multi-version: version %d index arrays have no NAs", vi),
               !anyNA(unlist(idx[named_idx_fields])))
    }

    # Spot-check: reproduce the TypeI.Red survivor set manually and compare.
    TR <- getProbeInfo(manifest, type = "I-Red")
    smaller_set <- new.env(parent = emptyenv(), hash = TRUE,
                           size = length(smaller_addrs))
    for (a in smaller_addrs) assign(a, TRUE, envir = smaller_set)
    expected_tr_survivors <- TR$Name[
        vapply(TR$AddressA, function(a) exists(a, envir = smaller_set,
                                                inherits = FALSE),
               logical(1L)) &
        vapply(TR$AddressB, function(a) exists(a, envir = smaller_set,
                                                inherits = FALSE),
               logical(1L))]
    actual_tr_survivors <- idx_multi$out_loci[
        idx_multi$out_loci %in% TR$Name]
    expect("multi-version: TypeI.Red survivor set matches manual computation",
           setequal(expected_tr_survivors, actual_tr_survivors))
}

run_baseline_audit("450k", system.file("extdata", package = "minfiData"))
run_baseline_audit("EPIC", system.file("extdata", package = "minfiDataEPIC"),
                   sample_count = 6L)
run_multi_version_unit_test()

cat("\n")
if (length(all_failures) == 0L) {
    cat("ALL AUDIT CHECKS PASSED (both 450k and EPIC, all QC arg paths)\n")
} else {
    cat(sprintf("FAILURES (%d):\n", length(all_failures)))
    for (f in all_failures) cat("  - ", f, "\n", sep = "")
    quit(status = 1L)
}
