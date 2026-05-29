# Pipeline-scaffolding function: take the inputs every methylation
# pre-processing pipeline needs as plain named arguments, validate
# every input we can check without touching IDAT bytes, run the fused
# reader, and return a result object the caller's analysis code plugs
# into.
#
# .validateArgs (internal) does all validation and the
# preliminary file I/O (samplesheet load, x-reactive CSV load, IDAT
# file.exists checks) without ever calling process.metharray.exp.
# Tests target it directly with synthetic fixtures so the full
# validation surface can be exercised in <2 s without loading minfi.
# pipeline.preprocess (exported) composes .validateArgs +
# process.metharray.exp.
#
# Type-and-range checks use base R's `stopifnot()` with named
# expressions (idiomatic since R 4.0): the name becomes the error
# message verbatim. Value-bearing errors (path missing, samplesheet
# malformed, etc.) use inline `stop(sprintf(...))` so the offending
# value appears in the message.

# Internal: validate every pre-processing input + load the supporting
# CSV files. Returns a list with the loaded samplesheet, resolved
# basenames, sheet path, and the cross-reactive probes CSV. Does NOT
# read any IDAT bytes -- it only checks that the files exist on disk.
.validateArgs <- function(
    dataDirectory,
    nonSpecificProbesPath,
    targetPattern,
    datasetClass,
    annotationPackage,
    sampleDetPThreshold,
    probeDetPThreshold,
    forceRebuild,
    readerWorkers,
    .check_annotation = function(pkg) requireNamespace(pkg, quietly = TRUE)) {

    # --- types + ranges -----------------------------------------------
    stopifnot(
        "`dataDirectory` must be a single non-empty string" =
            is.character(dataDirectory) && length(dataDirectory) == 1L &&
            !is.na(dataDirectory) && nzchar(dataDirectory),
        "`nonSpecificProbesPath` must be a single non-empty string" =
            is.character(nonSpecificProbesPath) &&
            length(nonSpecificProbesPath) == 1L &&
            !is.na(nonSpecificProbesPath) && nzchar(nonSpecificProbesPath),
        "`targetPattern` must be a single non-empty string" =
            is.character(targetPattern) && length(targetPattern) == 1L &&
            !is.na(targetPattern) && nzchar(targetPattern),
        "`datasetClass` must be a single non-empty string" =
            is.character(datasetClass) && length(datasetClass) == 1L &&
            !is.na(datasetClass) && nzchar(datasetClass),
        "`annotationPackage` must be a single non-empty string" =
            is.character(annotationPackage) &&
            length(annotationPackage) == 1L &&
            !is.na(annotationPackage) && nzchar(annotationPackage),
        "`sampleDetPThreshold` must be a single number in (0, 1)" =
            is.numeric(sampleDetPThreshold) &&
            length(sampleDetPThreshold) == 1L &&
            !is.na(sampleDetPThreshold) &&
            sampleDetPThreshold > 0 && sampleDetPThreshold < 1,
        "`probeDetPThreshold` must be a single number in (0, 1)" =
            is.numeric(probeDetPThreshold) &&
            length(probeDetPThreshold) == 1L &&
            !is.na(probeDetPThreshold) &&
            probeDetPThreshold > 0 && probeDetPThreshold < 1,
        "`forceRebuild` must be a single TRUE or FALSE" =
            is.logical(forceRebuild) && length(forceRebuild) == 1L &&
            !is.na(forceRebuild),
        "`readerWorkers` must be a positive integer" =
            is.numeric(readerWorkers) && length(readerWorkers) == 1L &&
            !is.na(readerWorkers) && readerWorkers >= 1L &&
            readerWorkers == as.integer(readerWorkers))

    # --- filesystem existence (value-bearing errors) ------------------
    if (!dir.exists(dataDirectory)) {
        stop(sprintf("`dataDirectory` (\"%s\") does not point to an existing directory.",
                     dataDirectory),
             call. = FALSE)
    }
    if (!file.exists(nonSpecificProbesPath)) {
        stop(sprintf("`nonSpecificProbesPath` (\"%s\") does not point to an existing file.",
                     nonSpecificProbesPath),
             call. = FALSE)
    }

    sheetPath <- paste0(dataDirectory, "/samplesheet_",
                        targetPattern, ".csv")
    if (!file.exists(sheetPath)) {
        stop(sprintf("`targetPattern` (\"%s\") does not resolve to an existing samplesheet at %s.",
                     targetPattern, sheetPath),
             call. = FALSE)
    }

    # --- annotation package installed ---------------------------------
    # .check_annotation is injectable so the pure tests can stub it
    # (calling requireNamespace on a real Illumina annotation package
    # transitively loads minfi, which defeats the point of the pure
    # runner). Default in production is requireNamespace.
    if (!.check_annotation(annotationPackage)) {
        stop(sprintf("`annotationPackage` (\"%s\") is not installed. Run BiocManager::install(\"%s\") and re-run the pipeline.",
                     annotationPackage, annotationPackage),
             call. = FALSE)
    }

    # --- samplesheet structure ----------------------------------------
    sampleData <- utils::read.csv(sheetPath, stringsAsFactors = FALSE)
    if (!"Basename" %in% names(sampleData)) {
        stop(sprintf("samplesheet at %s is missing the required `Basename` column.\n  Columns found: %s.",
                     sheetPath, paste(names(sampleData), collapse = ", ")),
             call. = FALSE)
    }
    if (any(is.na(sampleData$Basename)) || any(!nzchar(sampleData$Basename))) {
        stop(sprintf("samplesheet at %s has empty or NA Basename entries.",
                     sheetPath),
             call. = FALSE)
    }

    # --- IDAT files exist for every sample ----------------------------
    basenames <- paste0(dataDirectory, "/", sampleData$Basename)
    grn_paths <- paste0(basenames, "_Grn.idat")
    red_paths <- paste0(basenames, "_Red.idat")
    grn_missing <- !file.exists(grn_paths) & !file.exists(paste0(grn_paths, ".gz"))
    red_missing <- !file.exists(red_paths) & !file.exists(paste0(red_paths, ".gz"))
    if (any(grn_missing) || any(red_missing)) {
        bad <- basenames[grn_missing | red_missing]
        n_bad <- length(bad); n_show <- min(n_bad, 5L)
        stop(n_bad,
             " sample(s) from the samplesheet have missing IDAT files:\n  ",
             paste(bad[seq_len(n_show)], collapse = "\n  "),
             if (n_bad > n_show)
                 sprintf("\n  ... and %d more", n_bad - n_show) else "",
             "\n  (Looked for both .idat and .idat.gz under ",
             dataDirectory, ".)",
             call. = FALSE)
    }

    # --- cross-reactive probes CSV structure --------------------------
    xReactiveProbes <- utils::read.csv(file = nonSpecificProbesPath,
                                       stringsAsFactors = FALSE)
    if (!"TargetID" %in% names(xReactiveProbes)) {
        stop(sprintf("CSV at %s is missing the required `TargetID` column.\n  Columns found: %s.",
                     nonSpecificProbesPath,
                     paste(names(xReactiveProbes), collapse = ", ")),
             call. = FALSE)
    }

    list(sheetPath = sheetPath,
         sampleData = sampleData,
         basenames = basenames,
         xReactiveProbes = xReactiveProbes)
}

pipeline.preprocess <- function(
    dataDirectory,
    nonSpecificProbesPath,
    targetPattern,
    datasetClass,
    annotationPackage,
    sampleDetPThreshold = 0.01,
    probeDetPThreshold  = 0.01,
    forceRebuild        = FALSE,
    readerWorkers       = 1L,
    verbose             = 2L,
    .check_annotation   = function(pkg) requireNamespace(pkg, quietly = TRUE)) {

    parsed <- .validateArgs(
        dataDirectory         = dataDirectory,
        nonSpecificProbesPath = nonSpecificProbesPath,
        targetPattern         = targetPattern,
        datasetClass          = datasetClass,
        annotationPackage     = annotationPackage,
        sampleDetPThreshold   = sampleDetPThreshold,
        probeDetPThreshold    = probeDetPThreshold,
        forceRebuild          = forceRebuild,
        readerWorkers         = readerWorkers,
        .check_annotation     = .check_annotation)

    message(sprintf("Config validated: %d samples, %d cross-reactive probes.",
                    nrow(parsed$sampleData), nrow(parsed$xReactiveProbes)))

    gdsPath <- paste0(datasetClass, ".gds")
    if (!forceRebuild && file.exists(gdsPath)) {
        message(sprintf(
            "Reusing existing GDS file %s (set forceRebuild = TRUE to overwrite)",
            gdsPath))
        targets     <- parsed$sampleData
        keepSamples <- rep(TRUE, nrow(parsed$sampleData))
        keepProbes  <- NULL  # not recoverable from existing GDS alone
    } else {
        res <- process.metharray.exp(
            base                  = dataDirectory,
            targets               = parsed$sampleData,
            gds_path              = gdsPath,
            annotation_package    = annotationPackage,
            drop_probes           = parsed$xReactiveProbes$TargetID,
            sample_detP_threshold = sampleDetPThreshold,
            probe_detP_threshold  = probeDetPThreshold,
            verbose               = verbose,
            BPPARAM               = BiocParallel::MulticoreParam(
                                        workers = readerWorkers))
        targets     <- res$targets
        keepSamples <- res$keepSamples
        keepProbes  <- res$keepProbes
    }

    message(sprintf("Pre-processing finished: GDS at %s, %d samples surviving.",
                    gdsPath, nrow(targets)))

    invisible(list(gds_path    = gdsPath,
                   targets     = targets,
                   keepSamples = keepSamples,
                   keepProbes  = keepProbes))
}
