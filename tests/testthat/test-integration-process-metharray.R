# Tests for the fork's process.metharray() — the fused-pipeline reader
# that does read.metharray + detectionP + preprocessRaw + (es2gds |
# MethylSet wrap) in one per-sample pass.
#
# The MethylSet layout doubles as the equivalence target: process.metharray
# must produce exactly what preprocessRaw(read.metharray(...)) +
# detectionP(...) produces on the same IDATs. The QC arg paths
# (drop_probes, sample_detP_threshold, probe_detP_threshold) are checked
# against post-hoc subsets of the unfiltered output so any divergence
# means the in-function shortcut diverged from the manual equivalent.

skip_if_no_minfidata <- function() {
    skip_if_not_installed("minfiData")
    skip_if_not_installed("BiocParallel")
}

# Cache the heavy fixtures (read.metharray + preprocessRaw + detectionP
# + a no-QC process.metharray run) at file scope so the dozen-odd tests
# below do not each pay for the ~1 s read + assembly. testthat::local_*
# would cap the cache at one test_that block; this caches across the
# whole file.
.fork_fixtures <- new.env(parent = emptyenv())
.fixtures <- function() {
    if (!is.null(.fork_fixtures$ready)) return(.fork_fixtures)
    basenames <- minfidata_basenames()
    .fork_fixtures$basenames <- basenames
    .fork_fixtures$rgSet      <- read.metharray(basenames, verbose = 0L)
    .fork_fixtures$mSet_ref   <- preprocessRaw(.fork_fixtures$rgSet)
    .fork_fixtures$detP_ref   <- detectionP(.fork_fixtures$rgSet)
    .fork_fixtures$stream_full <- process.metharray(
        basenames, layout = "methylset", verbose = 0L)
    .fork_fixtures$ready <- TRUE
    .fork_fixtures
}

test_that("layout = 'methylset' returns a MethylSet byte-identical to preprocessRaw(read.metharray())", {
    skip_if_slow()
    skip_if_no_minfidata()
    f <- .fixtures()

    expect_s4_class(f$stream_full, "MethylSet")
    expect_identical(dim(f$stream_full), dim(f$mSet_ref))
    expect_identical(getMeth(f$stream_full),   getMeth(f$mSet_ref))
    expect_identical(getUnmeth(f$stream_full), getUnmeth(f$mSet_ref))
})

test_that("layout = 'methylset' stores detP byte-identical to detectionP() in metadata", {
    skip_if_slow()
    skip_if_no_minfidata()
    f <- .fixtures()
    detP_stream <- metadata(f$stream_full)$detP

    expect_false(is.null(detP_stream))
    expect_identical(unname(detP_stream), unname(f$detP_ref))
})

test_that("layout = 'methylset' carries the right annotation and feature/sample names", {
    skip_if_slow()
    skip_if_no_minfidata()
    f <- .fixtures()

    expect_identical(annotation(f$stream_full),  annotation(f$mSet_ref))
    expect_identical(featureNames(f$stream_full), featureNames(f$mSet_ref))
    expect_identical(colnames(f$stream_full),    colnames(f$mSet_ref))
    # preprocessMethod's "rg.norm" / "minfi" / "manifest" fields must match
    # what preprocessRaw stamps; "minfi" is a version string and matches
    # because both code paths run inside the same loaded package.
    pmFields <- c("rg.norm", "minfi", "manifest")
    expect_identical(preprocessMethod(f$stream_full)[pmFields],
                     preprocessMethod(f$mSet_ref)[pmFields])
})

test_that("layout = 'gds' writes a GDS file with the expected pipeline nodes", {
    skip_if_slow()
    skip_if_no_minfidata()
    skip_if_not_installed("bigmelon")
    skip_if_not_installed("gdsfmt")
    # process.metharray() calls createfn.gds() / put.attr.gdsn() unqualified
    # because it expects bigmelon (and gdsfmt) to be on the search path of
    # any pipeline writing GDS output, just like the worked pipeline.r does.
    suppressPackageStartupMessages({
        library(bigmelon)
        library(gdsfmt)
    })
    basenames <- minfidata_basenames()

    gds_path <- tempfile(fileext = ".gds")
    on.exit(unlink(gds_path), add = TRUE)
    res <- process.metharray(basenames, gds_path = gds_path,
                                layout = "gds", verbose = 0L)

    expect_true(file.exists(gds_path))
    gf <- gdsfmt::openfn.gds(gds_path)
    on.exit(gdsfmt::closefn.gds(gf), add = TRUE)
    node_names <- gdsfmt::ls.gdsn(gf)
    # bigmelon-compatible pipeline nodes; the raw signal layer
    # (methylated / unmethylated / pvals) plus the derived `betas` and
    # the manifest / phenotype / history scaffolding.
    for (expected in c("betas", "methylated", "unmethylated", "pvals",
                       "fData", "pData", "history")) {
        expect_true(expected %in% node_names,
                    info = sprintf("GDS missing node '%s'", expected))
    }
})

test_that("drop_probes shrinks output to (loci minus dropped) and preserves values", {
    skip_if_slow()
    skip_if_no_minfidata()
    f <- .fixtures()

    set.seed(1L)
    locusNames <- featureNames(f$stream_full)
    drop <- sample(locusNames, size = floor(length(locusNames) * 0.05))
    stream_dropped <- process.metharray(f$basenames, layout = "methylset",
                                           drop_probes = drop, verbose = 0L)

    kept <- setdiff(locusNames, drop)
    expect_equal(nrow(stream_dropped), length(kept))
    expect_identical(featureNames(stream_dropped),
                     locusNames[locusNames %in% kept])
    sub_idx <- match(featureNames(stream_dropped), featureNames(f$stream_full))
    expect_identical(getMeth(stream_dropped),
                     getMeth(f$stream_full)[sub_idx, , drop = FALSE])
    expect_identical(getUnmeth(stream_dropped),
                     getUnmeth(f$stream_full)[sub_idx, , drop = FALSE])
    expect_identical(metadata(stream_dropped)$detP,
                     metadata(f$stream_full)$detP[sub_idx, , drop = FALSE])
})

test_that("probe_detP_threshold drops only rows whose detP ever crosses the threshold", {
    skip_if_slow()
    skip_if_no_minfidata()
    f <- .fixtures()
    probe_thr <- 0.01

    stream_pf <- process.metharray(f$basenames, layout = "methylset",
                                      probe_detP_threshold = probe_thr,
                                      verbose = 0L)
    keep_p <- which(rowSums(metadata(f$stream_full)$detP >= probe_thr) == 0L)
    expect_equal(nrow(stream_pf), length(keep_p))
    expect_identical(featureNames(stream_pf),
                     featureNames(f$stream_full)[keep_p])
    expect_identical(getMeth(stream_pf),
                     getMeth(f$stream_full)[keep_p, , drop = FALSE])
})

test_that("sample_detP_threshold drops columns whose colMeans(detP) clears the threshold", {
    skip_if_slow()
    skip_if_no_minfidata()
    f <- .fixtures()
    cm <- colMeans(metadata(f$stream_full)$detP)
    if (length(unique(cm)) == 1L) {
        skip("All samples share identical colMeans(detP); no discriminating threshold")
    }
    sample_thr <- median(cm)
    stream_sf <- process.metharray(f$basenames, layout = "methylset",
                                      sample_detP_threshold = sample_thr,
                                      verbose = 0L)
    kept_samples <- which(cm < sample_thr)
    expect_equal(ncol(stream_sf), length(kept_samples))
    expect_identical(getMeth(stream_sf),
                     getMeth(f$stream_full)[, kept_samples, drop = FALSE])
    expect_identical(metadata(stream_sf)$detP,
                     metadata(f$stream_full)$detP[, kept_samples, drop = FALSE])
})

test_that("drop_probes + probe_detP_threshold combine to a single manual mask", {
    skip_if_slow()
    skip_if_no_minfidata()
    f <- .fixtures()
    set.seed(2L)
    probe_thr <- 0.01
    drop <- sample(featureNames(f$stream_full),
                   size = floor(nrow(f$stream_full) * 0.05))
    stream_both <- process.metharray(f$basenames, layout = "methylset",
                                        drop_probes = drop,
                                        probe_detP_threshold = probe_thr,
                                        verbose = 0L)
    keep_mask <- (!(featureNames(f$stream_full) %in% drop)) &
        (rowSums(metadata(f$stream_full)$detP >= probe_thr) == 0L)
    expect_equal(nrow(stream_both), sum(keep_mask))
    expect_identical(getMeth(stream_both),
                     getMeth(f$stream_full)[keep_mask, , drop = FALSE])
    expect_identical(getUnmeth(stream_both),
                     getUnmeth(f$stream_full)[keep_mask, , drop = FALSE])
})

test_that("layout = 'gds' refuses to run without gds_path", {
    skip_if_slow()
    expect_error(process.metharray(character(0), layout = "gds"),
                 regexp = "gds_path")
})

test_that("layout argument is validated against the allowed values", {
    skip_if_slow()
    # match.arg() builds the message; pin both allowed values so this
    # catches accidental removals of either layout from the choice set.
    expect_error(process.metharray(character(0), layout = "nonsense"),
                 regexp = "gds.*methylset")
})

test_that("verbose argument rejects out-of-range integers", {
    skip_if_slow()
    expect_error(process.metharray(character(0), layout = "methylset",
                                      verbose = 3L),
                 regexp = "verbose")
})

test_that("multi-version helper resolves to single-version on uniform input and intersects on mixed input", {
    skip_if_slow()
    # .streamingBuildIndices is the internal that drives mixed-array
    # cohort dispatch. The minfiData fixtures are uniform 450k so the
    # multi-version path is exercised here via a synthetic "smaller
    # version" that drops 1% of addresses from the same manifest --
    # this is the same construction dev/audit_streaming.R uses.
    skip_if_not_installed("minfiData")
    skip_if_not_installed("IlluminaHumanMethylation450kmanifest")

    # Use 450k's refN so .streamingResolveManifest picks the installed
    # 450k manifest deterministically.
    refN_450k <- 622399L
    mInfo <- minfi:::.streamingResolveManifest(refN_450k)
    manifest <- mInfo$manifest

    full_addrs <- as.character(sort(unique(c(
        getProbeInfo(manifest, type = "I-Red")$AddressA,
        getProbeInfo(manifest, type = "I-Red")$AddressB,
        getProbeInfo(manifest, type = "I-Green")$AddressA,
        getProbeInfo(manifest, type = "I-Green")$AddressB,
        getProbeInfo(manifest, type = "II")$AddressA,
        getControlAddress(manifest, controlType = "NEGATIVE")))))
    set.seed(7L)
    dropped <- sample(full_addrs, size = floor(length(full_addrs) * 0.01))
    smaller <- setdiff(full_addrs, dropped)

    idx_single <- minfi:::.streamingBuildIndices(manifest,
        list(full_addrs), drop_probes = NULL)
    locusNames <- getManifestInfo(manifest, "locusNames")
    expect_equal(length(idx_single$out_loci), length(locusNames))
    expect_equal(idx_single$n_versions, 1L)

    idx_multi <- minfi:::.streamingBuildIndices(manifest,
        list(full_addrs, smaller), drop_probes = NULL)
    expect_equal(idx_multi$n_versions, 2L)
    expect_true(all(idx_multi$out_loci %in% idx_single$out_loci))
    expect_lt(length(idx_multi$out_loci), length(idx_single$out_loci))
    for (per in idx_multi$per_version) {
        expect_false(anyNA(unlist(per[setdiff(names(per), "refN")])))
    }
})
