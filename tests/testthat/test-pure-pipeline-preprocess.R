# Pure tests for pipeline.preprocess()'s own guards -- the logic that
# runs after .validateArgs but before any IDAT byte is read, so it needs
# neither minfi nor real IDAT files. Behavioural coverage of the full
# read+QC+GDS pass lives in the integration suite.
#
# pipeline.preprocess lives in the minfi namespace; the pure runner
# sources it (see helper-pure.R).

test_that("pipeline.preprocess rejects a BPPARAM that is not a BiocParallelParam", {
    # Minimal valid on-disk fixture so .validateArgs passes and execution
    # reaches the BPPARAM resolution block.
    root <- tempfile("pp_")
    on.exit(unlink(root, recursive = TRUE), add = TRUE)
    data_dir <- file.path(root, "data")
    slide <- file.path(data_dir, "5723646052")
    dir.create(slide, recursive = TRUE)
    base <- file.path(slide, "5723646052_R02C02")
    file.create(paste0(base, "_Grn.idat"), paste0(base, "_Red.idat"))
    write.csv(
        data.frame(Sample_Name = "S1",
                   Basename = "5723646052/5723646052_R02C02",
                   stringsAsFactors = FALSE),
        file.path(data_dir, "samplesheet_real.csv"), row.names = FALSE)
    xreact_path <- file.path(root, "xreact.csv")
    write.csv(data.frame(TargetID = "cg00000029", stringsAsFactors = FALSE),
              xreact_path, row.names = FALSE)

    # A plain string fails the methods::is(..., "BiocParallelParam") guard
    # regardless of whether BiocParallel's classes are loaded, so this
    # errors before any IDAT/minfi work begins.
    expect_error(
        pipeline.preprocess(
            dataDirectory         = data_dir,
            nonSpecificProbesPath = xreact_path,
            targetPattern         = "real",
            datasetClass          = "pp_test",
            annotationPackage     = "IlluminaHumanMethylation450kanno.ilmn12.hg19",
            forceRebuild          = TRUE,
            BPPARAM               = "not-a-param",
            .check_annotation     = function(pkg) TRUE),
        regexp = "BPPARAM.*BiocParallelParam")
})

# ---- cache-reuse path (no IDAT read) ---------------------------------
#
# These build an on-disk fixture plus a real GDS at the datasetClass path,
# so pipeline.preprocess takes the .inspectExistingGDS cache-hit branch and
# never reaches process.metharray.exp. gdsfmt is namespace-qualified inside
# the helper, so only an install (not an attach, not minfi) is needed.

# Two slide samples; barcode is basename(Basename).
.pp_fixture <- function(barcodes = c("5723646052_R02C02", "5723646052_R04C01")) {
    root <- tempfile("ppcache_")
    data_dir <- file.path(root, "data")
    slide <- file.path(data_dir, "5723646052")
    dir.create(slide, recursive = TRUE)
    for (bc in barcodes) {
        base <- file.path(slide, bc)
        file.create(paste0(base, "_Grn.idat"), paste0(base, "_Red.idat"))
    }
    write.csv(
        data.frame(Sample_Name = paste0("S", seq_along(barcodes)),
                   Basename = file.path("5723646052", barcodes),
                   stringsAsFactors = FALSE),
        file.path(data_dir, "samplesheet_real.csv"), row.names = FALSE)
    xreact <- file.path(root, "xreact.csv")
    write.csv(data.frame(TargetID = "cg00000029", stringsAsFactors = FALSE),
              xreact, row.names = FALSE)
    list(root = root, data_dir = data_dir, xreact = xreact,
         datasetClass = file.path(root, "cohort"),
         gdsPath = file.path(root, "cohort.gds"))
}

# Minimal bigmelon-shaped GDS: betas matrix + pData/barcode.
.write_cache_gds <- function(path, barcodes) {
    g <- gdsfmt::createfn.gds(path)
    on.exit(gdsfmt::closefn.gds(g), add = TRUE)
    gdsfmt::add.gdsn(g, "betas",
                     val = matrix(0.5, nrow = 3L, ncol = length(barcodes)))
    gdsfmt::add.gdsn(g, "pData",
                     val = data.frame(barcode = barcodes,
                                      stringsAsFactors = FALSE))
    invisible(path)
}

test_that("pipeline.preprocess reuses a valid existing GDS instead of rebuilding", {
    skip_if_not_installed("gdsfmt")
    fx <- .pp_fixture()
    on.exit(unlink(fx$root, recursive = TRUE), add = TRUE)
    .write_cache_gds(fx$gdsPath, c("5723646052_R02C02", "5723646052_R04C01"))

    # BPPARAM = NULL (default) exercises the MulticoreParam derivation too.
    expect_message(
        res <- pipeline.preprocess(
            dataDirectory         = fx$data_dir,
            nonSpecificProbesPath = fx$xreact,
            targetPattern         = "real",
            datasetClass          = fx$datasetClass,
            annotationPackage     = "AnnoPkg",
            .check_annotation     = function(pkg) TRUE),
        "Reusing existing GDS")
    expect_equal(res$gds_path, fx$gdsPath)
    expect_equal(nrow(res$targets), 2L)
    expect_identical(res$keepSamples, c(TRUE, TRUE))
    expect_null(res$keepProbes)
})

test_that("pipeline.preprocess warns that a supplied BPPARAM ignores readerWorkers", {
    skip_if_not_installed("gdsfmt")
    fx <- .pp_fixture()
    on.exit(unlink(fx$root, recursive = TRUE), add = TRUE)
    .write_cache_gds(fx$gdsPath, c("5723646052_R02C02", "5723646052_R04C01"))

    expect_warning(
        pipeline.preprocess(
            dataDirectory         = fx$data_dir,
            nonSpecificProbesPath = fx$xreact,
            targetPattern         = "real",
            datasetClass          = fx$datasetClass,
            annotationPackage     = "AnnoPkg",
            readerWorkers         = 2L,
            BPPARAM               = BiocParallel::SerialParam(),
            .check_annotation     = function(pkg) TRUE),
        regexp = "readerWorkers.*ignored")
})

test_that("pipeline.preprocess warns when the cached GDS has samples absent from the sheet", {
    skip_if_not_installed("gdsfmt")
    fx <- .pp_fixture()
    on.exit(unlink(fx$root, recursive = TRUE), add = TRUE)
    # GDS holds one barcode the samplesheet does not -> unmatched > 0.
    .write_cache_gds(fx$gdsPath, c("5723646052_R02C02", "9999999999_R01C01"))

    expect_warning(
        suppressMessages(pipeline.preprocess(
            dataDirectory         = fx$data_dir,
            nonSpecificProbesPath = fx$xreact,
            targetPattern         = "real",
            datasetClass          = fx$datasetClass,
            annotationPackage     = "AnnoPkg",
            .check_annotation     = function(pkg) TRUE)),
        regexp = "not present in the current")
})

test_that("pipeline.preprocess rebuilds when an existing GDS is unreadable", {
    skip_if_not_installed("gdsfmt")
    fx <- .pp_fixture()
    on.exit(unlink(fx$root, recursive = TRUE), add = TRUE)
    # A corrupt (non-GDS) file at the cache path -> .inspectExistingGDS
    # returns NULL -> the rebuild branch runs. process.metharray.exp then
    # stops because the (fake) annotation package is not installed, which is
    # exactly the rebuild path we want to exercise without real IDAT reads.
    writeLines("corrupt", fx$gdsPath)
    expect_error(
        suppressMessages(pipeline.preprocess(
            dataDirectory         = fx$data_dir,
            nonSpecificProbesPath = fx$xreact,
            targetPattern         = "real",
            datasetClass          = fx$datasetClass,
            annotationPackage     = "AnnoPkg",
            .check_annotation     = function(pkg) TRUE)),
        regexp = "annotation package not installed")
})
