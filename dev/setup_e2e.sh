#!/bin/bash
# Set up an end-to-end test workspace under dev/scratch (mounted from
# host, persists across ilo invocations) and run pipeline.r against it.
set -e
WS=dev/scratch/pipeline_e2e
rm -rf "$WS"
mkdir -p "$WS/data/5723646052" "$WS/data/5723646053"

SRC=/usr/local/lib/R/site-library/minfiData/extdata
for slide in 5723646052 5723646053; do
    for f in "$SRC/$slide"/*.idat; do
        ln -s "$f" "$WS/data/$slide/$(basename "$f")"
    done
done

cat > "$WS/data/samplesheet_real.csv" <<'EOF'
Sample_Name,Basename
S1,5723646052/5723646052_R02C02
S2,5723646052/5723646052_R04C01
S3,5723646052/5723646052_R05C02
S4,5723646053/5723646053_R04C02
S5,5723646053/5723646053_R05C02
S6,5723646053/5723646053_R06C02
EOF

cat > "$WS/data/xreact.csv" <<'EOF'
TargetID
cg00000029
cg00000108
cg00000109
cg00000165
cg00000236
EOF

WS_ABS="$(pwd)/$WS"
# Inline-config pipeline.r for the test workspace. Mirrors the shape
# of the shipped pipeline.r (CONFIG block at the top, PIPELINE block
# below) but with values substituted for the test fixtures.
cat > "$WS/pipeline.r" <<RPIPE
suppressPackageStartupMessages({
    library(minfi)
    library(bigmelon)
})

# === CONFIG =========================================================
dataDirectory         <- "$WS_ABS/data"
nonSpecificProbesPath <- "$WS_ABS/data/xreact.csv"
targetPattern         <- "real"
datasetClass          <- "e2e_test"
annotationPackage     <- "IlluminaHumanMethylation450kanno.ilmn12.hg19"
sampleDetPThreshold   <- 0.01
probeDetPThreshold    <- 0.01
forceRebuild          <- TRUE
readerWorkers         <- 2L

outlyxPerc             <- 0.5
forceRenorm            <- TRUE
gdsPlatform            <- "450k"
compositeCellType      <- "Blood"
cellTypes              <- c("CD8T", "CD4T", "NK", "Bcell", "Mono", "Gran")
referencePlatform      <- "IlluminaHumanMethylation450k"
estimateCellCountsPerc <- 1

# === PIPELINE =======================================================
# Phase 0: fail fast on analysis-phase settings before the expensive
# pre-processing pass (mirrors pipeline.r; arg names are plain-quoted here
# rather than backtick-quoted to stay safe inside this unquoted heredoc).
stopifnot(
    "outlyxPerc must be a single number in (0, 1]" =
        is.numeric(outlyxPerc) && length(outlyxPerc) == 1L &&
        !is.na(outlyxPerc) && outlyxPerc > 0 && outlyxPerc <= 1,
    "forceRenorm must be a single TRUE or FALSE" =
        is.logical(forceRenorm) && length(forceRenorm) == 1L &&
        !is.na(forceRenorm),
    "gdsPlatform must be one of 450k, EPIC" =
        is.character(gdsPlatform) && length(gdsPlatform) == 1L &&
        gdsPlatform %in% c("450k", "EPIC"),
    "referencePlatform must be a recognised Illumina platform" =
        is.character(referencePlatform) && length(referencePlatform) == 1L &&
        referencePlatform %in% c("IlluminaHumanMethylation450k",
                                 "IlluminaHumanMethylationEPIC",
                                 "IlluminaHumanMethylationEPICv2"),
    "compositeCellType must be a single non-empty string" =
        is.character(compositeCellType) && length(compositeCellType) == 1L &&
        nzchar(compositeCellType),
    "cellTypes must be a non-empty character vector" =
        is.character(cellTypes) && length(cellTypes) >= 1L &&
        all(nzchar(cellTypes)),
    "estimateCellCountsPerc must be a single positive number" =
        is.numeric(estimateCellCountsPerc) &&
        length(estimateCellCountsPerc) == 1L &&
        !is.na(estimateCellCountsPerc) && estimateCellCountsPerc > 0)

.referencePkg <- sprintf("FlowSorted.%s.%s", compositeCellType,
                         sub("IlluminaHumanMethylation", "", referencePlatform))
if (!requireNamespace(.referencePkg, quietly = TRUE)) {
    stop(sprintf("reference-data package %s is not installed.", .referencePkg),
         call. = FALSE)
}

res <- pipeline.preprocess(
    dataDirectory         = dataDirectory,
    nonSpecificProbesPath = nonSpecificProbesPath,
    targetPattern         = targetPattern,
    datasetClass          = datasetClass,
    annotationPackage     = annotationPackage,
    sampleDetPThreshold   = sampleDetPThreshold,
    probeDetPThreshold    = probeDetPThreshold,
    forceRebuild          = forceRebuild,
    readerWorkers         = readerWorkers)

gds <- openfn.gds(res\$gds_path, readonly = FALSE)
tryCatch({

message("Detecting outliers")
outliers <- outlyx(gds, plot = FALSE, perc = outlyxPerc)
out <- outliers[which(outliers\$outliers == "TRUE"), ]
write.table(out, file = paste0("outliers_", datasetClass, ".txt"),
            quote = FALSE, row.names = FALSE, col.names = TRUE, sep = "\\t")
mvout <- outliers[which(outliers\$mv == "TRUE"), ]
write.table(mvout, file = paste0("mv_outliers_", datasetClass, ".txt"),
            quote = FALSE, row.names = FALSE, col.names = TRUE, sep = "\\t")

# Atomic normalisation: dasen writes a scratch node, promoted to normbetas
# only on success so a crashed dasen cannot leave a half-written node.
if (forceRenorm || !("normbetas" %in% ls.gdsn(gds))) {
    message("Normalizing")
    scratch <- "normbetas_building"
    if (scratch %in% ls.gdsn(gds)) delete.gdsn(index.gdsn(gds, scratch))
    add.gdsn(gds, scratch)
    dasen(gds, node = scratch)
    if ("normbetas" %in% ls.gdsn(gds)) delete.gdsn(index.gdsn(gds, "normbetas"))
    rename.gdsn(index.gdsn(gds, scratch), "normbetas")
}

message("Performing Principal Components Analysis")
pca <- prcomp(gds, node.name = "normbetas", method = "quick")
pdf(paste0("pca_", datasetClass, ".pdf"))
plot(pca)
dev.off()

message("Estimating cell type proportions")
cells <- estimateCellCounts.gds(
    gds, gdPlatform = gdsPlatform, bn = "normbetas",
    perc = estimateCellCountsPerc, compositeCellType = compositeCellType,
    cellTypes = cellTypes, referencePlatform = referencePlatform)
write.table(cells, file = paste0("cellTypes_", datasetClass, ".txt"),
            quote = FALSE, row.names = FALSE, col.names = TRUE, sep = "\\t")

}, finally = closefn.gds(gds))
RPIPE

# /tmp/rlib is ephemeral inside the container. Install the local fork of
# minfi into it on every run if missing -- the pre-installed image
# carries upstream Bioc minfi at /usr/local/lib/R/site-library, which
# lacks the fork-specific functions; /tmp/rlib comes first on
# .libPaths() so the fork wins lookup precedence. (FlowSorted.Blood.450k
# is now baked into the container image via dev/Containerfile.)
mkdir -p /tmp/rlib

if [ ! -d /tmp/rlib/minfi ]; then
    echo "===== installing local fork of minfi into /tmp/rlib =====" >&2
    # Copy the source tree to a temp dir and strip the
    # importClassesFrom(GenomeInfoDb, Seqinfo) line from NAMESPACE.
    # The Bioc-devel GenomeInfoDb in this container no longer exports
    # Seqinfo as a class -- this is an upstream-Bioc version drift that
    # is unrelated to the fork's actual changes; the real repo NAMESPACE
    # is left untouched.
    SRC=/tmp/minfi_install_src
    rm -rf "$SRC"
    cp -aL . "$SRC"
    sed -i '/importClassesFrom(GenomeInfoDb, Seqinfo)/d' "$SRC/NAMESPACE"
    R CMD INSTALL -l /tmp/rlib --no-byte-compile --no-test-load \
        --no-help --no-html --no-multiarch \
        "$SRC" >&2
fi

echo "===== invoking Rscript pipeline.r =====" >&2
# R_LIBS_USER=/tmp/rlib so library(minfi) picks up the fork install
# created above (the upstream minfi pre-installed in the container
# would otherwise win the search path).
cd "$WS" && R_LIBS_USER=/tmp/rlib Rscript pipeline.r
