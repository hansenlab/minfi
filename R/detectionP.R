# Internal generics ------------------------------------------------------------

# NOTE: `...` are additional arguments passed to methods.
setGeneric(
    ".detectionP",
    function(Red, Green, locusNames, controlIdx, TypeI.Red, TypeI.Green, TypeII,
             ...)
        standardGeneric(".detectionP"),
    signature = c("Red", "Green"))

# Internal methods -------------------------------------------------------------

# Matrix method: per-column-independent inner loop, so it parallelises
# trivially over samples via BPPARAM. With MulticoreParam the forked
# workers see Red/Green via copy-on-write (no per-task IPC for the
# matrices); with SnowParam Red/Green are serialised per task, which can
# be expensive on very large cohorts -- prefer MulticoreParam on Linux/
# macOS for the biggest win.
#
# The hot loop also avoids the character-rowname lookups the original
# code did on every sample. Master pre-computes the integer row offsets
# of every address it needs (control probes, TypeI Red AddressA/B, TypeI
# Green AddressA/B, TypeII AddressA) and the integer destinations in the
# output row order (TypeI.Red$Name etc. -> position in locusNames);
# workers then index Red/Green positionally instead of by character.
setMethod(
    ".detectionP",
    c("matrix", "matrix"),
    function(Red, Green, locusNames, controlIdx, TypeI.Red, TypeI.Green, TypeII,
             verbose = 0L, BPPARAM = SerialParam()) {
        verbose <- .normalize_verbose(verbose)

        # Per-sample control-probe summary stats (cheap, single sequential
        # pass over the control rows; not worth parallelising).
        rBg <- Red[controlIdx, , drop = FALSE]
        gBg <- Green[controlIdx, , drop = FALSE]
        rMu <- colMedians(rBg); rSd <- colMads(rBg)
        gMu <- colMedians(gBg); gSd <- colMads(gBg)
        rm(rBg, gBg)

        # Pre-resolve every address as an integer position into the IDAT's
        # row order so the worker's hot loop is pure positional indexing.
        ref_addr      <- rownames(Red)
        tr_addrA_pos  <- match(TypeI.Red$AddressA,   ref_addr)
        tr_addrB_pos  <- match(TypeI.Red$AddressB,   ref_addr)
        tg_addrA_pos  <- match(TypeI.Green$AddressA, ref_addr)
        tg_addrB_pos  <- match(TypeI.Green$AddressB, ref_addr)
        tii_addrA_pos <- match(TypeII$AddressA,      ref_addr)
        tr_out  <- match(TypeI.Red$Name,   locusNames)
        tg_out  <- match(TypeI.Green$Name, locusNames)
        tii_out <- match(TypeII$Name,      locusNames)
        n_loci  <- length(locusNames)
        n_samples <- ncol(Red)

        detP <- matrix(NA_real_, nrow = n_loci, ncol = n_samples,
                       dimnames = list(locusNames, colnames(Red)))

        # Serial fast path: inline loop, direct writes into pre-allocated
        # detP slice. No bpmapply wrapper, no intermediate matrix copy.
        # Matches upstream's loop shape but with integer-indexed reads.
        if (is(BPPARAM, "SerialParam") && verbose < 2L) {
            for (j in seq_len(n_samples)) {
                intensity <- Red[tr_addrA_pos, j] + Red[tr_addrB_pos, j]
                detP[tr_out, j] <- pnorm(intensity, mean = 2 * rMu[j],
                                         sd = 2 * rSd[j], lower.tail = FALSE)
                intensity <- Green[tg_addrA_pos, j] + Green[tg_addrB_pos, j]
                detP[tg_out, j] <- pnorm(intensity, mean = 2 * gMu[j],
                                         sd = 2 * gSd[j], lower.tail = FALSE)
                intensity <- Red[tii_addrA_pos, j] + Green[tii_addrA_pos, j]
                detP[tii_out, j] <- pnorm(intensity, mean = rMu[j] + gMu[j],
                                          sd = rSd[j] + gSd[j],
                                          lower.tail = FALSE)
            }
            return(detP)
        }

        # Parallel path: per-column tasks. BiocParallel dispatches via
        # mclapply for MulticoreParam (efficient queue across forked
        # workers), so explicit chunking is unnecessary -- each task
        # returns a length-n_loci numeric vector. Master walks the
        # result list and slice-writes column-by-column, freeing each
        # slot as it goes so peak memory stays at detP + one column
        # instead of detP + all-columns.
        compute_col <- function(j, Red, Green, rMu, rSd, gMu, gSd,
                                tr_addrA_pos, tr_addrB_pos, tr_out,
                                tg_addrA_pos, tg_addrB_pos, tg_out,
                                tii_addrA_pos, tii_out, n_loci) {
            out <- rep(NA_real_, n_loci)
            intensity <- Red[tr_addrA_pos, j] + Red[tr_addrB_pos, j]
            out[tr_out] <- pnorm(intensity, mean = 2 * rMu[j], sd = 2 * rSd[j],
                                 lower.tail = FALSE)
            intensity <- Green[tg_addrA_pos, j] + Green[tg_addrB_pos, j]
            out[tg_out] <- pnorm(intensity, mean = 2 * gMu[j], sd = 2 * gSd[j],
                                 lower.tail = FALSE)
            intensity <- Red[tii_addrA_pos, j] + Green[tii_addrA_pos, j]
            out[tii_out] <- pnorm(intensity, mean = rMu[j] + gMu[j],
                                  sd = rSd[j] + gSd[j], lower.tail = FALSE)
            out
        }

        col_list <- .bpmapply_with_progress(
            FUN       = compute_col,
            iter_args = list(j = seq_len(n_samples)),
            MoreArgs  = list(
                Red = Red, Green = Green,
                rMu = rMu, rSd = rSd, gMu = gMu, gSd = gSd,
                tr_addrA_pos = tr_addrA_pos, tr_addrB_pos = tr_addrB_pos,
                tr_out = tr_out,
                tg_addrA_pos = tg_addrA_pos, tg_addrB_pos = tg_addrB_pos,
                tg_out = tg_out,
                tii_addrA_pos = tii_addrA_pos, tii_out = tii_out,
                n_loci = n_loci),
            BPPARAM   = BPPARAM,
            verbose   = verbose,
            label     = "detectionP")

        # NB: replacing the slot with `numeric(0)` (NOT NULL, which would
        # remove the element and break the seq_along walk) lets the GC
        # reclaim each per-column vector as we copy it into detP, so peak
        # memory stays at ~detP + one column instead of detP + all-columns.
        for (j in seq_along(col_list)) {
            detP[, j] <- col_list[[j]]
            col_list[[j]] <- numeric(0)
        }
        detP
    }
)

setMethod(
    ".detectionP",
    c("DelayedMatrix", "DelayedMatrix"),
    function(Red, Green, locusNames, controlIdx, TypeI.Red, TypeI.Green, TypeII,
             BPREDO = list(), BPPARAM = SerialParam()) {
        # Set up intermediate RealizationSink object of appropriate dimensions
        # and type
        # NOTE: This is ultimately coerced to the output DelayedMatrix objects,
        #       `detP`
        detP_sink <- DelayedArray::AutoRealizationSink(
            dim = c(length(locusNames), ncol(Red)),
            dimnames = list(locusNames, colnames(Red)),
            type = "double")
        on.exit(close(detP_sink))

        # Set up ArrayGrid instances over `Red` and `Green` as well as
        # "parallel" ArrayGrid instance over `detP_sink`.
        Red_grid <- colAutoGrid(Red)
        Green_grid <- colAutoGrid(Green)
        detP_sink_grid <- RegularArrayGrid(
            refdim = dim(detP_sink),
            spacings = c(nrow(detP_sink), ncol(detP_sink) / length(Red_grid)))
        # Sanity check ArrayGrid objects have the same dim
        stopifnot(dim(Red_grid) == dim(Green_grid),
                  dim(Red_grid) == dim(detP_sink_grid))

        # Loop over blocks of `Red` and `Green` and write to `detP_sink`
        blockMapplyWithRealization(
            FUN = .detectionP,
            Red = Red,
            Green = Green,
            MoreArgs = list(
                locusNames = locusNames,
                controlIdx = controlIdx,
                TypeI.Red = TypeI.Red,
                TypeI.Green = TypeI.Green,
                TypeII = TypeII),
            sinks = list(detP_sink),
            dots_grids = list(Red_grid, Green_grid),
            sinks_grids = list(detP_sink_grid),
            BPREDO = BPREDO,
            BPPARAM = BPPARAM)

        # Return as DelayedMatrix
        as(detP_sink, "DelayedArray")
    }
)

# Exported functions -----------------------------------------------------------

# TODO: Document: because we simultaneously walk over column-blocks of
#       `Red` and `Green`, the number of elements loaded into memory is
#       doubled. If running into memory issues, try halving
#       getOption("DelayedArray.block.size")
detectionP <- function(rgSet, type = "m+u", verbose = 0L,
                       BPPARAM = SerialParam()) {
    .isRGOrStop(rgSet)

    # Extract data to pass to low-level function that constructs `detP`
    locusNames <- getManifestInfo(rgSet, "locusNames")
    controlIdx <- getControlAddress(rgSet, controlType = "NEGATIVE")
    Red <- getRed(rgSet)
    Green <- getGreen(rgSet)
    TypeI.Red <- getProbeInfo(rgSet, type = "I-Red")
    TypeI.Green <- getProbeInfo(rgSet, type = "I-Green")
    TypeII <- getProbeInfo(rgSet, type = "II")

    # Construct `detP`
    detP <- .detectionP(
        Red = Red,
        Green = Green,
        locusNames = locusNames,
        controlIdx = controlIdx,
        TypeI.Red = TypeI.Red,
        TypeI.Green = TypeI.Green,
        TypeII = TypeII,
        verbose = verbose,
        BPPARAM = BPPARAM)

    detP
}
