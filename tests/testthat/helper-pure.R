# Makes the fork's internal helpers callable by bare name from the
# test-pure-*.R files, so those tests can run without library(minfi)
# (which loads the Bioconductor dependency chain and is the dominant
# ~10 s of wall time).
#
# - When minfi is loaded (standard runner, coverage runner): pull the
#   bindings from the installed namespace. Calls that reference other
#   minfi imports (DelayedArray, etc.) keep resolving correctly because
#   the function values are the namespace ones, not freshly sourced.
# - When minfi is NOT loaded (pure runner): source the R/ files directly
#   into the helper env. Pure tests don't exercise paths that need
#   Bioconductor imports, so the lack of namespace import resolution
#   doesn't bite.

.pure_helpers <- c(
    # Per-sample reader internals
    ".normalize_verbose",
    ".guessArrayTypes",
    ".alignProbeAddresses",
    ".streamingResolveManifest",
    ".streamingBuildIndices",
    ".bytes_human",
    ".bytes_human_count",
    ".bpmapply_try",
    ".bpmapply_with_progress",
    ".default.450k.annotation",
    ".default.epic.annotation",
    ".default.27k.annotation",
    ".default.allergy.annotation",
    ".default.epicv2.annotation",
    "process.metharray.exp",
    # utils.R base-R helpers (no minfi S4 classes needed for the paths
    # the pure tests exercise -- the .isXOrStop guards are tested only on
    # their error branches, where is() returns FALSE for a plain object).
    "logit2",
    "ilogit2",
    ".show.annotation",
    ".show.preprocessMethod",
    ".getManifestString",
    ".getAnnotationString",
    ".betaFromMethUnmeth",
    ".NA_type",
    ".pDataFix",
    ".harmonizeSex",
    ".harmonizeDataFrames",
    ".isGenomicOrStop",
    ".isMethylOrStop",
    ".isRGOrStop",
    ".isMatrixBacked",
    ".isDelayedArrayBacked",
    ".isMethylOrRatio",
    "getMethSignal",
    # Pipeline scaffolding (validation lives inline via stopifnot +
    # inline stop, no separate helper file)
    ".validateArgs",
    ".inspectExistingGDS",
    "pipeline.preprocess")

if ("minfi" %in% loadedNamespaces()) {
    .ns <- asNamespace("minfi")
    for (.n in .pure_helpers) {
        if (exists(.n, envir = .ns, inherits = FALSE)) {
            assign(.n, get(.n, envir = .ns), envir = environment())
        }
    }
    if (exists(".n", inherits = FALSE)) rm(.n)
    rm(.ns)
} else {
    .src <- function(f) testthat::test_path("..", "..", "R", f)
    sys.source(.src("utils.R"),               envir = environment())
    sys.source(.src("zzz.R"),                 envir = environment())
    sys.source(.src("read.meth.R"),           envir = environment())
    sys.source(.src("read.meth.streaming.R"), envir = environment())
    sys.source(.src("pipeline.preprocess.R"), envir = environment())
    rm(.src)
}
rm(.pure_helpers)
