# Pure tests for the base-R helpers in R/utils.R. These exercise the
# string/array/logic helpers that need neither minfi S4 objects nor I/O.
# The .isXOrStop guards are tested only on their error branches, where
# is() returns FALSE for a plain object; their success branches need real
# minfi objects and live in the integration suite.

# ---- logit transforms ------------------------------------------------

test_that("logit2 / ilogit2 are inverse transforms", {
    expect_equal(logit2(0.5), 0)
    expect_equal(ilogit2(0), 0.5)
    x <- c(0.1, 0.4, 0.9)
    expect_equal(ilogit2(logit2(x)), x)
})

# ---- .getManifestString ----------------------------------------------

test_that(".getManifestString resolves scalar and named annotations", {
    expect_equal(.getManifestString("IlluminaHumanMethylation450k"),
                 "IlluminaHumanMethylation450kmanifest")
    expect_equal(
        unname(.getManifestString(c(array = "IlluminaHumanMethylationEPIC",
                                    annotation = "ilm10b4.hg19"))),
        "IlluminaHumanMethylationEPICmanifest")
})

test_that(".getManifestString rejects Unknown and unrecognised shapes", {
    expect_error(.getManifestString("Unknown"), "Unknown")
    expect_error(.getManifestString(c(array = "Unknown", annotation = "x")),
                 "Unknown")
    expect_error(.getManifestString(c("a", "b")),
                 "unable to get the manifest string")
})

# ---- .getAnnotationString --------------------------------------------

test_that(".getAnnotationString resolves scalar and named annotations", {
    expect_equal(.getAnnotationString("ilmn12.hg19"), "ilmn12.hg19anno")
    expect_equal(
        unname(.getAnnotationString(c(array = "IlluminaHumanMethylation450k",
                                      annotation = "ilmn12.hg19"))),
        "IlluminaHumanMethylation450kanno.ilmn12.hg19")
})

test_that(".getAnnotationString rejects Unknown and unrecognised shapes", {
    expect_error(.getAnnotationString("Unknown"), "Unknown")
    expect_error(.getAnnotationString(c(array = "Unknown", annotation = "x")),
                 "Unknown")
    expect_error(.getAnnotationString(c("a", "b")),
                 "unable to get the annotation string")
})

# ---- .show.annotation / .show.preprocessMethod -----------------------

test_that(".show.annotation prints scalar and named annotations", {
    expect_output(.show.annotation("450k"), "array: 450k")
    expect_output(
        .show.annotation(c(array = "450k", annotation = "ilmn12.hg19")),
        "annotation: ilmn12.hg19")
})

test_that(".show.preprocessMethod handles all three input shapes", {
    expect_output(.show.preprocessMethod(c("Raw", "1.0", "2.0")),
                  "Method: Raw")            # length 3, names assigned
    expect_output(.show.preprocessMethod(character(0)),
                  "Method: unknown")        # length 0 -> unknown
    expect_output(
        .show.preprocessMethod(c(rg.norm = "Raw", minfi = "1", manifest = "2")),
        "minfi version: 1")                 # already named
})

# ---- .NA_type / .pDataFix --------------------------------------------

test_that(".NA_type yields a typed NA", {
    expect_identical(.NA_type("integer"), NA_integer_)
    expect_identical(.NA_type("character"), NA_character_)
    expect_identical(.NA_type("double"), NA_real_)
})

test_that(".pDataFix coerces known columns to character and leaves others", {
    df <- data.frame(Slide = factor("S1"), Array = factor("A1"),
                     keepme = 1:1, stringsAsFactors = FALSE)
    out <- .pDataFix(df)
    expect_type(out$Slide, "character")
    expect_type(out$Array, "character")
    expect_identical(out$keepme, 1L)        # untouched
})

# ---- class guards (error branches only) ------------------------------

test_that(".isXOrStop guards reject objects of the wrong class", {
    expect_error(.isGenomicOrStop(list()), "GenomicMethylSet")
    expect_error(.isMethylOrStop(list()), "MethylSet")
    expect_error(.isRGOrStop(list()), "RGChannelSet")
    expect_error(.isMatrixBacked(1), "SummarizedExperiment")
    expect_error(.isDelayedArrayBacked(1), "SummarizedExperiment")
})

test_that(".isMethylOrRatio is FALSE for a non-minfi object", {
    expect_false(.isMethylOrRatio(1))
})

# ---- .harmonizeSex / .harmonizeDataFrames ----------------------------

test_that(".harmonizeSex is an unimplemented stub", {
    expect_error(.harmonizeSex(c("M", "F")), "function not done")
})

test_that(".harmonizeDataFrames rejects non-DataFrame inputs", {
    expect_error(.harmonizeDataFrames(1, 2), "DataFrame")
})

# ---- getMethSignal ----------------------------------------------------

test_that("getMethSignal validates the `what` argument", {
    expect_error(getMethSignal(NULL, what = "Gamma"), "should be one of")
})
