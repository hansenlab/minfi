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
