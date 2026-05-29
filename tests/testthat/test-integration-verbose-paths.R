# verbose = 0L is the silent default; 1L surfaces phase summaries +
# per-sample worker reads; 2L additionally surfaces master-side progress
# (every chunk completes), array-resolved messages, memory footprints,
# and QC drop details. These tests pin that each level emits the
# messages the example pipeline relies on for long-running runs (the
# user passes verbose = 2L for big cohorts so the terminal does not look
# frozen). They also exercise the per-chunk dispatch in
# .bpmapply_with_progress, which only runs at verbose >= 2.

skip_if_no_minfidata <- function() {
    skip_if_not_installed("minfiData")
    skip_if_not_installed("BiocParallel")
}

test_that("read.metharray(verbose = 1L) prints worker reads + phase summary", {
    skip_if_slow()
    skip_if_no_minfidata()
    basenames <- minfidata_basenames()
    msgs <- capture_messages(read.metharray(basenames, verbose = 1L))
    expect_true(any(grepl("Reading .+_Grn\\.idat", msgs)))
    expect_true(any(grepl("Read idat files in", msgs)))
    expect_true(any(grepl("Creating data matrices", msgs)))
    expect_true(any(grepl("Instantiating final object", msgs)))
})

test_that("read.metharray(verbose = 2L) additionally prints worker count + Array resolution + chunk progress", {
    skip_if_slow()
    skip_if_no_minfidata()
    basenames <- minfidata_basenames()
    msgs <- capture_messages(read.metharray(basenames, verbose = 2L))
    expect_true(any(grepl("IDAT pair\\(s\\) found", msgs)))
    expect_true(any(grepl("Reference probe count", msgs)))
    expect_true(any(grepl("Array: IlluminaHumanMethylation450k", msgs)))
    # The chunked-progress dispatch in .bpmapply_with_progress
    expect_true(any(grepl("\\[read.metharray\\] progress", msgs)))
})

test_that("process.metharray(verbose = 1L) prints phase summaries", {
    skip_if_slow()
    skip_if_no_minfidata()
    basenames <- minfidata_basenames()
    msgs <- capture_messages(
        process.metharray(basenames, layout = "methylset", verbose = 1L))
    expect_true(any(grepl("Reading .+_Grn\\.idat", msgs)))
    expect_true(any(grepl("Read \\+ computed columns in", msgs)))
    expect_true(any(grepl("Assembling output matrices", msgs)))
})

test_that("process.metharray(verbose = 2L) prints header scan + array resolution + chunk progress + footprint", {
    skip_if_slow()
    skip_if_no_minfidata()
    basenames <- minfidata_basenames()
    msgs <- capture_messages(
        process.metharray(basenames, layout = "methylset", verbose = 2L))
    expect_true(any(grepl("scanning IDAT headers", msgs)))
    expect_true(any(grepl("Array resolved", msgs)))
    expect_true(any(grepl("IDAT pair\\(s\\) found", msgs)))
    expect_true(any(grepl("\\[process.metharray\\] progress", msgs)))
    expect_true(any(grepl("Assembled .* matrices", msgs)))
})

test_that("process.metharray(verbose = 2L, layout = 'gds') prints GDS write + file size", {
    skip_if_slow()
    skip_if_no_minfidata()
    skip_if_not_installed("bigmelon")
    skip_if_not_installed("gdsfmt")
    suppressPackageStartupMessages({
        library(bigmelon)
        library(gdsfmt)
    })
    basenames <- minfidata_basenames()
    gds_path <- tempfile(fileext = ".gds")
    on.exit(unlink(gds_path), add = TRUE)
    msgs <- capture_messages(
        process.metharray(basenames, gds_path = gds_path,
                             layout = "gds", verbose = 2L))
    expect_true(any(grepl("Writing GDS", msgs)))
    expect_true(any(grepl("GDS file size", msgs)))
})

test_that("process.metharray(verbose = 1L) prints loci-kept message when drop_probes shrinks the manifest", {
    skip_if_slow()
    skip_if_no_minfidata()
    basenames <- minfidata_basenames()
    # Drop the first 1000 probes -- triggers the "loci kept after
    # drop_probes" message in process.metharray.
    msgs <- capture_messages({
        # The manifest's locus names are stable across calls; grab them
        # from a tiny-output run first.
        ref <- process.metharray(basenames, layout = "methylset",
                                    verbose = 0L)
        drop <- featureNames(ref)[seq_len(1000L)]
        process.metharray(basenames, layout = "methylset",
                             drop_probes = drop, verbose = 1L)
    })
    expect_true(any(grepl("loci kept after drop_probes", msgs)))
})

test_that("process.metharray(verbose = 1L) prints QC-drops message when probe_detP_threshold drops probes", {
    skip_if_slow()
    skip_if_no_minfidata()
    basenames <- minfidata_basenames()
    msgs <- capture_messages(
        process.metharray(basenames, layout = "methylset",
                             probe_detP_threshold = 0.001, verbose = 1L))
    expect_true(any(grepl("QC drops .+ probes", msgs)))
})
