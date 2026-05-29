# Streaming IDAT reader: fuses read.metharray + detectionP + preprocessRaw +
# es2gds (plus the standard post-read sample/probe QC) into a single
# per-sample pass.
#
# The function operates entirely on integer address positions in the IDAT's
# row order -- the master pre-reads the first file's rownames once, converts
# every manifest-derived address vector into integer offsets, and ships those
# (much cheaper to serialise and to index into) to the workers. The workers
# never see character addresses; their hot loop is pure positional indexing.
#
# Three optional QC arguments fold the historical post-streaming dance
# (re-open GDS, read pvals, compute masks, delete + rewrite every node) into
# the master loop, so the GDS file ends up the right size on the first write
# instead of being rewritten in place:
#
#   drop_probes               character vector of CpG names to skip at
#                             compute time (sex/x-reactive probes, etc.)
#   sample_detP_threshold     drop samples with colMeans(detP) >= threshold
#   probe_detP_threshold      drop probes with any sample's detP >= threshold
#
# Mixed probe-count cohorts (same array type, e.g. early-access vs final-
# release EPIC) are auto-detected: the function always runs a quick parallel
# header pre-pass to learn each IDAT's probe count, then restricts the
# output to addresses present in every distinct version and dispatches the
# right per-version index table to each worker. For a uniform cohort the
# pre-pass adds no measurable cost (it amortises into the data pass via the
# OS file cache) and the multi-version path degenerates to a single entry.
#
# `layout = "gds"` matches the on-disk node structure that
# bigmelon::es2gds(preprocessRaw(read.metharray(...))) produces.
#
# `layout = "methylset"` returns a minfi MethylSet (detP attached as
# metadata(out)$detP). With all three QC args left at NULL the output is
# identical to preprocessRaw(read.metharray(...)).

# Internal helpers -------------------------------------------------------------

# Multi-version index builder. `version_addrs` is a list of per-version
# address vectors (typically one entry; multiple when the cohort has
# mixed probe counts -- e.g. early-access EPIC ~1.03M probes + final-
# release EPIC ~1.05M probes). The returned indices are arranged so a
# worker handed a `version_id` does pure positional indexing into its
# own IDAT's row order.
#
# The output locus set is the *intersection* of:
#   - probes whose addresses are present in EVERY version's address list
#     (multi-version safety),
#   - probes not in `drop_probes` (user filter).
#
# In the common single-version case the intersection is trivially the
# full address set, drop_probes is the only filter, and the output is
# identical to what the original .streamingBuildIndices produced. The
# single-version path therefore stays byte-equivalent.
.streamingBuildIndices <- function(manifest, version_addrs, drop_probes) {
    stopifnot(is.list(version_addrs), length(version_addrs) >= 1L)

    TypeI.Red   <- getProbeInfo(manifest, type = "I-Red")
    TypeI.Green <- getProbeInfo(manifest, type = "I-Green")
    TypeII      <- getProbeInfo(manifest, type = "II")
    locusNames  <- getManifestInfo(manifest, "locusNames")
    controlAddr <- getControlAddress(manifest, controlType = "NEGATIVE")

    # 1. For each version, build an O(1) lookup environment over its
    # addresses; an address is "available" iff it is in every version's env.
    addr_envs <- lapply(version_addrs, function(addrs) {
        e <- new.env(parent = emptyenv(), hash = TRUE, size = length(addrs))
        for (a in addrs) assign(a, TRUE, envir = e)
        e
    })
    addr_in_all <- if (length(version_addrs) == 1L) {
        # Single-version fast path: every probe address is in the only
        # version, so addr_in_all is constant TRUE -- skip the lookups.
        function(addrs) rep(TRUE, length(addrs))
    } else {
        function(addrs) {
            keep <- rep(TRUE, length(addrs))
            for (e in addr_envs) {
                for (i in seq_along(addrs)) {
                    if (keep[i] && !exists(addrs[i], envir = e,
                                            inherits = FALSE)) {
                        keep[i] <- FALSE
                    }
                }
            }
            keep
        }
    }

    # 2. Filter probe tables to probes whose addresses are present in EVERY
    #    version's address list. AddressB only exists for TypeI probes.
    TR_addr_ok <- addr_in_all(TypeI.Red$AddressA) &
                  addr_in_all(TypeI.Red$AddressB)
    TG_addr_ok <- addr_in_all(TypeI.Green$AddressA) &
                  addr_in_all(TypeI.Green$AddressB)
    TII_addr_ok <- addr_in_all(TypeII$AddressA)
    TypeI.Red   <- TypeI.Red[TR_addr_ok, ]
    TypeI.Green <- TypeI.Green[TG_addr_ok, ]
    TypeII      <- TypeII[TII_addr_ok, ]

    # 3. Apply drop_probes filter (a user-supplied character vector of CpG
    #    names to skip at compute time).
    drop_set <- if (is.null(drop_probes)) character(0L) else drop_probes
    TypeI.Red   <- TypeI.Red[!(TypeI.Red$Name   %in% drop_set), ]
    TypeI.Green <- TypeI.Green[!(TypeI.Green$Name %in% drop_set), ]
    TypeII      <- TypeII[!(TypeII$Name %in% drop_set), ]

    # 4. out_loci preserves the manifest locusNames order, minus dropped
    #    probes and probes whose addresses didn't survive the intersection.
    survivors <- c(TypeI.Red$Name, TypeI.Green$Name, TypeII$Name)
    out_loci  <- locusNames[locusNames %in% survivors]

    # 5. Restrict control probes to addresses present in every version.
    controlAddr <- controlAddr[addr_in_all(controlAddr)]

    # 6. For each version, build the integer index arrays the worker uses.
    #    Every match() here MUST succeed (we already pruned to the
    #    intersection), so anyNA() is a hard assertion failure.
    build_one_version <- function(addr) {
        idx <- list(
            ctrl_pos        = match(controlAddr, addr),
            TI_Red_addrA    = match(TypeI.Red$AddressA, addr),
            TI_Red_addrB    = match(TypeI.Red$AddressB, addr),
            TI_Red_out      = match(TypeI.Red$Name, out_loci),
            TI_Green_addrA  = match(TypeI.Green$AddressA, addr),
            TI_Green_addrB  = match(TypeI.Green$AddressB, addr),
            TI_Green_out    = match(TypeI.Green$Name, out_loci),
            TII_addrA       = match(TypeII$AddressA, addr),
            TII_out         = match(TypeII$Name, out_loci),
            refN            = length(addr))
        # Defensive invariant: out_loci is the address-intersection of
        # every version's IDAT, so every name in it must resolve in the
        # current version's address vector. Only fires if the intersection
        # logic above (Reduce("intersect", ...)) has been broken.
        # nocov start
        if (anyNA(unlist(idx[setdiff(names(idx), "refN")]))) {
            stop("[process.metharray] internal: address present in ",
                 "intersection but match failed -- this is a bug")
        }
        # nocov end
        idx
    }
    per_version_indices <- lapply(version_addrs, build_one_version)

    list(
        per_version  = per_version_indices,
        out_loci     = out_loci,
        n_out        = length(out_loci),
        n_versions   = length(version_addrs))
}

# Per-sample worker. Every address reference is a pre-resolved integer
# offset into THIS sample's IDAT row order; for multi-version cohorts the
# master picks the right index table per sample via `version_id`.
.streamingComputeColumns <- function(g_file, r_file, version_id,
                                     per_version_idx, n_out, verbose) {
    idx  <- per_version_idx[[version_id]]
    refN <- idx$refN

    if (verbose >= 1L) message("[process.metharray] Reading ", basename(g_file))
    gQ <- readIDAT(g_file)[["Quants"]]
    if (verbose >= 1L) message("[process.metharray] Reading ", basename(r_file))
    rQ <- readIDAT(r_file)[["Quants"]]
    # Defensive invariant: master pre-scans every IDAT's header and
    # picks the version_id that matches its probe count, so worker-side
    # this should never see a mismatch. Only fires if the header scan
    # at line ~320 returned a different value from the data read here.
    # nocov start
    if (nrow(gQ) != refN || nrow(rQ) != refN) {
        stop("[process.metharray] IDAT probe count for ", basename(g_file),
             " (", nrow(gQ), ") does not match version ", version_id,
             "'s expected ", refN, " probes")
    }
    # nocov end
    gMean <- gQ[, "Mean"]
    rMean <- rQ[, "Mean"]
    rm(gQ, rQ)

    rBg <- rMean[idx$ctrl_pos]; gBg <- gMean[idx$ctrl_pos]
    rMu <- median(rBg); rSd <- mad(rBg)
    gMu <- median(gBg); gSd <- mad(gBg)

    Meth   <- integer(n_out)
    Unmeth <- integer(n_out)
    detP   <- numeric(n_out)

    iR <- rMean[idx$TI_Red_addrA] + rMean[idx$TI_Red_addrB]
    detP[idx$TI_Red_out]   <- pnorm(iR, mean = 2 * rMu, sd = 2 * rSd, lower.tail = FALSE)
    Meth[idx$TI_Red_out]   <- rMean[idx$TI_Red_addrB]
    Unmeth[idx$TI_Red_out] <- rMean[idx$TI_Red_addrA]

    iG <- gMean[idx$TI_Green_addrA] + gMean[idx$TI_Green_addrB]
    detP[idx$TI_Green_out]   <- pnorm(iG, mean = 2 * gMu, sd = 2 * gSd, lower.tail = FALSE)
    Meth[idx$TI_Green_out]   <- gMean[idx$TI_Green_addrB]
    Unmeth[idx$TI_Green_out] <- gMean[idx$TI_Green_addrA]

    iII <- rMean[idx$TII_addrA] + gMean[idx$TII_addrA]
    detP[idx$TII_out]   <- pnorm(iII, mean = rMu + gMu, sd = rSd + gSd, lower.tail = FALSE)
    Meth[idx$TII_out]   <- gMean[idx$TII_addrA]
    Unmeth[idx$TII_out] <- rMean[idx$TII_addrA]

    list(Meth = Meth, Unmeth = Unmeth, detP = detP)
}

.streamingResolveManifest <- function(refN) {
    arrayAnn <- .guessArrayTypes(refN)
    if (arrayAnn["array"] == "Unknown") {
        stop("[process.metharray] could not infer array type from ",
             refN, " probes")
    }
    annTuple <- c(array = unname(arrayAnn["array"]),
                  annotation = unname(arrayAnn["annotation"]))
    list(annTuple = annTuple, manifest = getManifest(annTuple))
}

.streamingWriteGDS <- function(gds_path, Meth, Unmeth, detP, betas,
                               sampleNames, annTuple, annot_df, pData_df,
                               compress = "LZ4_RA") {
    bmln <- createfn.gds(gds_path)
    on.exit(closefn.gds(bmln), add = TRUE)

    # Compression applies to the four bulk-numeric matrices (the only
    # ones large enough for it to matter). gdsfmt reads compressed nodes
    # transparently, so bigmelon's downstream (dasen, prcomp.gds,
    # estimateCellCounts.gds) is unaffected aside from the smaller I/O.
    add.gdsn(bmln, "betas",        val = betas, compress = compress)
    add.gdsn(bmln, "methylated",   val = Meth,  compress = compress)
    add.gdsn(bmln, "unmethylated", val = Unmeth, compress = compress)
    add.gdsn(bmln, "pvals",        val = detP,  compress = compress)

    fd <- as.data.frame(lapply(annot_df, as.character), stringsAsFactors = FALSE)
    add.gdsn(bmln, "fData", val = fd, check = FALSE)

    if (is.null(pData_df)) {
        pData_df <- data.frame(barcode = sampleNames, stringsAsFactors = FALSE)
    } else {
        pData_df <- data.frame(barcode = sampleNames,
                               lapply(pData_df, as.character),
                               stringsAsFactors = FALSE)
    }
    add.gdsn(bmln, "pData", val = pData_df)

    history.submitted <- as.character(Sys.time())
    history_df <- data.frame(submitted = history.submitted,
                             finished  = as.character(Sys.time()),
                             command   = paste0("Streaming process.metharray (minfi ",
                                                packageVersion("minfi"), ")"),
                             stringsAsFactors = FALSE)
    add.gdsn(bmln, "history", val = history_df)

    fData_cols <- names(fd)
    rowna <- fData_cols[head(c(grep("targetID", fData_cols, ignore.case = TRUE),
                               grep("name",     fData_cols, ignore.case = TRUE),
                               grep("Probe_ID", fData_cols, ignore.case = TRUE)),
                             1L)]
    pData_cols <- names(pData_df)
    colna <- pData_cols[head(c(grep("sampleID", pData_cols, ignore.case = TRUE),
                               grep("barcode",  pData_cols, ignore.case = TRUE),
                               grep("name",     pData_cols, ignore.case = TRUE)),
                             1L)]
    add.gdsn(bmln, "paths",
             val = c(paste0("fData/", rowna), paste0("pData/", colna)))
    invisible(gds_path)
}

# Exported function ------------------------------------------------------------

process.metharray <- function(basenames,
                                 gds_path = NULL,
                                 pData = NULL,
                                 drop_probes = NULL,
                                 sample_detP_threshold = NULL,
                                 probe_detP_threshold = NULL,
                                 layout = c("gds", "methylset"),
                                 compress = "LZ4_RA",
                                 verbose = 0L,
                                 BPPARAM = SerialParam()) {
    verbose <- .normalize_verbose(verbose)
    layout <- match.arg(layout)
    if (layout == "gds" && is.null(gds_path)) {
        stop("`gds_path` is required when layout = \"gds\"")
    }
    if (!is.null(sample_detP_threshold)) {
        stopifnot(is.numeric(sample_detP_threshold),
                  length(sample_detP_threshold) == 1L,
                  sample_detP_threshold > 0, sample_detP_threshold < 1)
    }
    if (!is.null(probe_detP_threshold)) {
        stopifnot(is.numeric(probe_detP_threshold),
                  length(probe_detP_threshold) == 1L,
                  probe_detP_threshold > 0, probe_detP_threshold < 1)
    }

    basenames <- sub("_Grn\\.idat.*", "", basenames)
    basenames <- sub("_Red\\.idat.*", "", basenames)
    stopifnot(!anyDuplicated(basenames))
    G.files <- paste(basenames, "_Grn.idat", sep = "")
    names(G.files) <- basename(basenames)
    these.dont.exists <- !file.exists(G.files)
    if (any(these.dont.exists)) {
        G.files[these.dont.exists] <- paste0(G.files[these.dont.exists], ".gz")
    }
    if (!all(file.exists(G.files))) {
        noexits <- sub("\\.gz", "", G.files[!file.exists(G.files)])
        stop("The following specified files do not exist:",
             paste(noexits, collapse = ", "))
    }
    R.files <- paste(basenames, "_Red.idat", sep = "")
    names(R.files) <- basename(basenames)
    these.dont.exists <- !file.exists(R.files)
    if (any(these.dont.exists)) {
        R.files[these.dont.exists] <- paste0(R.files[these.dont.exists], ".gz")
    }
    if (!all(file.exists(R.files))) {
        noexits <- sub("\\.gz", "", R.files[!file.exists(R.files)])
        stop("The following specified files do not exist:",
             paste(noexits, collapse = ", "))
    }

    # Pre-read first IDAT to anchor the reference probe count + address order.
    refQ <- readIDAT(G.files[[1L]])[["Quants"]]
    refN <- nrow(refQ)
    refAddr <- rownames(refQ)
    rm(refQ)

    mInfo <- .streamingResolveManifest(refN)
    manifest <- mInfo$manifest
    annTuple <- mInfo$annTuple

    # ---- Version auto-detection -----------------------------------------------
    # Mixed probe-count cohorts (same array type, different versions -- e.g.
    # early-access vs final-release EPIC) are detected automatically via a
    # quick parallel header-only scan. On a uniform cohort the scan amortises
    # into the OS file cache for the data pass that follows, so the overhead
    # is within run-to-run noise even at N=1000+.
    if (verbose >= 2L) {
        message("[process.metharray] scanning IDAT headers for probe counts")
    }
    nProbes_per_file <- unlist(bplapply(G.files, function(f) {
        as.integer(readIDAT(f, what = "nSNPsRead"))
    }, BPPARAM = BPPARAM), use.names = FALSE)
    distinct_n <- sort(unique(nProbes_per_file))

    # For each distinct probe count, capture its address order. We already
    # have refAddr for `refN`; read just the others.
    version_addrs <- list()
    version_addrs[[as.character(refN)]] <- refAddr
    for (n in distinct_n) {
        key <- as.character(n)
        if (!is.null(version_addrs[[key]])) next
        idx <- match(n, nProbes_per_file)
        version_addrs[[key]] <- rownames(readIDAT(G.files[[idx]])[["Quants"]])
    }
    # Order versions by probe count (ascending) for deterministic dispatch.
    version_addrs <- version_addrs[as.character(distinct_n)]

    sample_version_id <- match(nProbes_per_file, distinct_n)

    if (verbose >= 2L) {
        message(sprintf(
            "[process.metharray] %d IDAT pair(s) found; %d worker(s) via %s",
            length(G.files), bpnworkers(BPPARAM), class(BPPARAM)[1L]))
        message(sprintf(
            "[process.metharray] Array resolved: %s / %s (refN=%d)",
            annTuple["array"], annTuple["annotation"], refN))
        if (length(distinct_n) > 1L) {
            counts <- tabulate(sample_version_id, nbins = length(distinct_n))
            mix <- paste(sprintf("%d probes x %d samples",
                                  distinct_n, counts), collapse = "; ")
            message(sprintf(
                "[process.metharray] mixed-version cohort detected: %s", mix))
        }
    }

    if (!is.null(drop_probes)) {
        drop_probes <- as.character(drop_probes)
    }
    indices <- .streamingBuildIndices(manifest, version_addrs, drop_probes)
    if (indices$n_out == 0L) {
        stop("[process.metharray] no loci left after drop_probes + ",
             "multi-version intersection")
    }
    if (verbose >= 1L) {
        total_loci <- length(getManifestInfo(manifest, "locusNames"))
        if (indices$n_out < total_loci) {
            message(sprintf(
                "[process.metharray] loci kept after drop_probes%s: %d -> %d (skipping %d)",
                if (length(distinct_n) > 1L) " + multi-version intersect" else "",
                total_loci, indices$n_out, total_loci - indices$n_out))
        } else if (verbose >= 2L) {
            message(sprintf(
                "[process.metharray] no drop_probes: %d loci kept",
                indices$n_out))
        }
    }

    stime <- system.time({
        sampleData <- .bpmapply_with_progress(
            FUN = .streamingComputeColumns,
            iter_args = list(g_file = G.files, r_file = R.files,
                             version_id = sample_version_id),
            MoreArgs = list(
                per_version_idx = indices$per_version,
                n_out           = indices$n_out,
                verbose         = verbose),
            BPPARAM = BPPARAM, verbose = verbose,
            label   = "process.metharray")
    })[3]
    if (verbose >= 1L) {
        message(sprintf(
            "[process.metharray] Read + computed columns in %.1f seconds (%.1f file/s)",
            stime, length(G.files) / max(stime, 0.001)))
    }

    k <- length(sampleData)
    sampleNames <- names(G.files)
    nLoci <- indices$n_out
    out_loci <- indices$out_loci

    pull <- function(field, type) {
        m <- matrix(do.call(type, list(1L)),
                    nrow = nLoci, ncol = k,
                    dimnames = list(out_loci, sampleNames))
        for (j in seq_len(k)) {
            m[, j] <- sampleData[[j]][[field]]
            sampleData[[j]][[field]] <<- NULL
        }
        m
    }
    if (verbose >= 1L) {
        message("[process.metharray] Assembling output matrices ... ",
                appendLF = FALSE)
    }
    Meth   <- pull("Meth",   "integer")
    Unmeth <- pull("Unmeth", "integer")
    detP   <- pull("detP",   "double")
    rm(sampleData)
    if (verbose >= 1L) message("done")
    if (verbose >= 2L) {
        message(sprintf(
            "[process.metharray] Assembled %d x %d matrices (~%s for Meth+Unmeth+detP)",
            nLoci, k,
            .bytes_human(list(Meth, Unmeth, detP))))
    }

    # --- integrated post-stream QC ------------------------------------------
    keepSamples <- if (is.null(sample_detP_threshold)) {
        rep(TRUE, k)
    } else {
        colMeans(detP) < sample_detP_threshold
    }
    keepProbes <- if (is.null(probe_detP_threshold)) {
        rep(TRUE, nLoci)
    } else {
        rowSums(detP[, keepSamples, drop = FALSE] >= probe_detP_threshold) == 0L
    }
    if (!all(keepSamples) || !all(keepProbes)) {
        if (verbose >= 1L) {
            message(sprintf(
                "[process.metharray] QC drops %d/%d samples, %d/%d probes",
                sum(!keepSamples), k, sum(!keepProbes), nLoci))
        }
        if (verbose >= 2L && sum(!keepSamples) > 0L && sum(!keepSamples) <= 20L) {
            message(sprintf(
                "[process.metharray] dropped samples: %s",
                paste(sampleNames[!keepSamples], collapse = ", ")))
        }
        Meth   <- Meth  [keepProbes, keepSamples, drop = FALSE]
        Unmeth <- Unmeth[keepProbes, keepSamples, drop = FALSE]
        detP   <- detP  [keepProbes, keepSamples, drop = FALSE]
        out_loci    <- out_loci[keepProbes]
        sampleNames <- sampleNames[keepSamples]
        if (!is.null(pData)) pData <- pData[keepSamples, , drop = FALSE]
        nLoci <- length(out_loci)
        k     <- length(sampleNames)
    }

    Mclip <- pmax(Meth, 0L)
    Uclip <- pmax(Unmeth, 0L)
    Betas <- Mclip / (Mclip + Uclip)
    rm(Mclip, Uclip)

    if (layout == "methylset") {
        if (is.null(pData)) {
            pData_DF <- DataFrame(row.names = sampleNames)
        } else {
            pData_DF <- as(pData, "DataFrame")
            rownames(pData_DF) <- sampleNames
        }
        out <- MethylSet(Meth = Meth, Unmeth = Unmeth,
                         annotation = annTuple,
                         colData = pData_DF)
        out@preprocessMethod <- c(
            rg.norm  = "Raw (no normalization or bg correction)",
            minfi    = as.character(packageVersion("minfi")),
            manifest = as.character(
                packageVersion(.getManifestString(annTuple))))
        metadata(out)$detP <- detP
        metadata(out)$keepSamples <- keepSamples
        metadata(out)$keepProbes  <- keepProbes
        return(out)
    }

    # layout == "gds"
    annot_df <- getAnnotation(.getAnnotationString(annTuple))
    annot_df <- annot_df[match(out_loci, annot_df$Name), , drop = FALSE]
    if (verbose >= 1L) {
        message("[process.metharray] Writing GDS ... ", appendLF = FALSE)
    }
    wstime <- system.time({
        .streamingWriteGDS(gds_path = gds_path,
                           Meth = Meth, Unmeth = Unmeth, detP = detP,
                           betas = Betas,
                           sampleNames = sampleNames,
                           annTuple = annTuple,
                           annot_df = annot_df, pData_df = pData,
                           compress = compress)
    })[3]
    if (verbose >= 1L) message(sprintf("done in %.1f seconds", wstime))
    if (verbose >= 2L && file.exists(gds_path)) {
        message(sprintf("[process.metharray] GDS file size: %s (%s)",
                        .bytes_human_count(file.size(gds_path)),
                        gds_path))
    }
    invisible(list(gds_path = gds_path,
                   keepSamples = keepSamples,
                   keepProbes  = keepProbes))
}

# Experiment-level wrapper around process.metharray(). Bundles the
# orchestration that every fork-using pipeline repeats: resolve IDAT
# basenames from a samplesheet (+ optional base dir), load the
# annotation package, derive sex-chromosome probe names if asked,
# concatenate them with any caller-supplied drop_probes, and call
# process.metharray() with layout = "gds". Returns the filtered
# samplesheet (post-QC sample drops applied) alongside the gds_path
# and keep masks, so the caller can plug them straight into a
# downstream analysis without re-deriving them.
#
# Mirrors read.metharray.exp() so users familiar with the upstream
# experiment-level reader find this naturally.
process.metharray.exp <- function(base = NULL,
                                  targets,
                                  gds_path,
                                  annotation_package,
                                  drop_probes = NULL,
                                  drop_sex_chromosomes = TRUE,
                                  sample_detP_threshold = NULL,
                                  probe_detP_threshold = NULL,
                                  compress = "LZ4_RA",
                                  verbose = 0L,
                                  BPPARAM = SerialParam()) {
    # ---- input validation -------------------------------------------------
    if (missing(targets) || !is.data.frame(targets)) {
        stop("`targets` must be a data.frame (or DataFrame) with a Basename column.")
    }
    if (!"Basename" %in% names(targets)) {
        stop("`targets` is missing the required `Basename` column.")
    }
    if (missing(gds_path) || !is.character(gds_path) || length(gds_path) != 1L ||
            is.na(gds_path) || !nzchar(gds_path)) {
        stop("`gds_path` must be a single non-empty string.")
    }
    if (missing(annotation_package) || !is.character(annotation_package) ||
            length(annotation_package) != 1L || is.na(annotation_package) ||
            !nzchar(annotation_package)) {
        stop("`annotation_package` must be a single non-empty string ",
             "naming an installed Illumina*anno.* Bioconductor package.")
    }
    if (!is.logical(drop_sex_chromosomes) || length(drop_sex_chromosomes) != 1L ||
            is.na(drop_sex_chromosomes)) {
        stop("`drop_sex_chromosomes` must be a single TRUE or FALSE.")
    }

    # ---- resolve basenames ------------------------------------------------
    # Differs from read.metharray.exp() deliberately: file.path joins
    # base with targets$Basename without a basename() strip, so the
    # typical Illumina samplesheet convention of
    # `Basename = "<slide>/<array>"` (one slide-directory per chip) works
    # directly. Pass `base = NULL` and full paths in `targets$Basename`
    # if you have already pre-resolved.
    files <- if (!is.null(base)) {
        file.path(base, targets$Basename)
    } else {
        targets$Basename
    }

    # ---- annotation loading + sex-chromosome probe lookup -----------------
    sex_probes <- character(0L)
    if (drop_sex_chromosomes) {
        if (!requireNamespace(annotation_package, quietly = TRUE)) {
            stop("annotation package not installed: ", annotation_package,
                 ". Install with BiocManager::install(\"",
                 annotation_package, "\").")
        }
        # getAnnotation's internal dispatch looks the annotation object up
        # by `package:<name>` on the search path, so requireNamespace
        # alone is not enough -- we need library() to attach. The single
        # exported object has the same name as the package itself.
        suppressPackageStartupMessages(
            library(annotation_package, character.only = TRUE))
        ann_obj <- get(annotation_package)
        ann_df <- getAnnotation(ann_obj)
        sex_probes <- ann_df$Name[ann_df$chr %in% c("chrX", "chrY")]
    }

    all_drop <- unique(c(sex_probes, as.character(drop_probes)))
    if (length(all_drop) == 0L) all_drop <- NULL

    # ---- delegate to process.metharray ------------------------------------
    res <- process.metharray(
        basenames             = files,
        gds_path              = gds_path,
        pData                 = targets,
        drop_probes           = all_drop,
        sample_detP_threshold = sample_detP_threshold,
        probe_detP_threshold  = probe_detP_threshold,
        layout                = "gds",
        compress              = compress,
        verbose               = verbose,
        BPPARAM               = BPPARAM)

    # Filter the supplied samplesheet by the sample-QC mask so the caller
    # gets a one-to-one targets frame for the surviving GDS columns.
    res$targets <- targets[res$keepSamples, , drop = FALSE]
    invisible(res)
}
