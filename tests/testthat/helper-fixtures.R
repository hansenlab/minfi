# Shared fixtures for the fork's testthat suite. Every reader test in this
# directory runs against the minfiData 450k IDATs and (optionally) the
# minfiDataEPIC IDATs; these helpers locate them and skip the calling
# test gracefully if the dataset package is not installed in the
# environment the tests are being run in.

minfidata_basenames <- function() {
    skip_if_not_installed("minfiData")
    baseDir <- system.file("extdata", package = "minfiData")
    files <- list.files(baseDir, pattern = "_Grn\\.idat$",
                        recursive = TRUE, full.names = TRUE)
    sub("_Grn\\.idat$", "", files)
}

minfidataepic_basenames <- function() {
    skip_if_not_installed("minfiDataEPIC")
    baseDir <- system.file("extdata", package = "minfiDataEPIC")
    files <- list.files(baseDir, pattern = "_Grn\\.idat$",
                        recursive = TRUE, full.names = TRUE)
    sub("_Grn\\.idat$", "", files)
}

# Gate for tests that read real IDATs, write GDS files, or otherwise
# perform non-trivial I/O. Unit tests should not call this; integration
# files call it at the top of every test_that block. The runner sets
# MINFI_RUN_INTEGRATION=1 when --integration is passed; coverage runs
# always set it because integration paths are where most of the lines
# under measurement actually execute.
skip_if_slow <- function() {
    if (!nzchar(Sys.getenv("MINFI_RUN_INTEGRATION"))) {
        skip("integration test (real IDAT I/O); set MINFI_RUN_INTEGRATION=1 to run")
    }
}
