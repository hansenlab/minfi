# pipeline.r --- Illumina methylation analysis pipeline.
#
# Single-file driver: the CONFIG block at the top declares every
# per-study setting; the PIPELINE block below runs pre-processing
# (config in, QC'd GDS out, all inside the package) and the analysis
# on the resulting GDS.
#
# To run on your own data:
#   1. Edit the CONFIG block below with your real paths + identifiers.
#   2. Rscript pipeline.r
#
# To analyse multiple cohorts, copy this file (`pipeline-cohort1.r`,
# `pipeline-cohort2.r`, ...) and edit the CONFIG block in each copy.

suppressPackageStartupMessages({
    library(minfi)
    library(bigmelon)
})

# ====================================================================
# === CONFIG (edit me) ===============================================
# ====================================================================

# --- Pre-processing inputs (consumed by pipeline.preprocess) -----------
#
# Directory containing IDAT files + the samplesheet CSV. The
# samplesheet must be named `samplesheet_<targetPattern>.csv` and
# must contain a `Basename` column with one row per sample (the slide
# subdirectory in the Basename is preserved).
dataDirectory         <- "/path/to/idat-directory"

# Path to the cross-reactive / non-specific probes CSV. Must have a
# column named `TargetID` listing CpG names. Common source: Chen et
# al. 2013 (PMID 23314698) for 450k, McCartney et al. 2016 for EPIC.
nonSpecificProbesPath <- "/path/to/non-specific-probes.csv"

# Component of the samplesheet filename: targetPattern = "batch1"
# expects samplesheet_batch1.csv under dataDirectory.
targetPattern         <- "batch1"

# Prefix for every output file the pipeline writes (GDS, txt, plots).
# Pick something cohort-specific so multiple analyses do not collide.
datasetClass          <- "my_study"

# Annotation R package; must be installed. For 450k use
# IlluminaHumanMethylation450kanno.ilmn12.hg19; for EPIC use
# IlluminaHumanMethylationEPICanno.ilm10b4.hg19; for EPIC v2 use
# IlluminaHumanMethylationEPICv2anno.20a1.hg38.
annotationPackage     <- "IlluminaHumanMethylationEPICanno.ilm10b4.hg19"

# Sample- and probe-level detection-p QC thresholds. A sample is
# dropped if its mean detection-p >= sampleDetPThreshold; a probe is
# dropped if any surviving sample's detection-p >= probeDetPThreshold.
sampleDetPThreshold   <- 0.01
probeDetPThreshold    <- 0.01

# Cache toggle: when FALSE and a GDS at <datasetClass>.gds already
# exists, pipeline.preprocess skips the read pass and reuses it. Flip to
# TRUE to force a rebuild (e.g. after changing IDAT sources / QC).
forceRebuild          <- FALSE

# IDAT-reader worker count. detectCores(logical = FALSE) returns
# physical cores; leave one free for the OS and other interactive work.
readerWorkers         <- max(1L, parallel::detectCores(logical = FALSE) - 1L)

# --- Analysis settings (used by the PIPELINE block below) -----------
# bigmelon::outlyx() percentile for outlier detection.
outlyxPerc             <- 0.01

# Cache toggle for dasen: skip normalisation if `normbetas` already
# exists in the GDS. Flip to TRUE to redo.
forceRenorm            <- FALSE

# Passed straight through to bigmelon::estimateCellCounts.gds().
gdsPlatform            <- "EPIC"
compositeCellType      <- "Blood"
cellTypes              <- c("CD8T", "CD4T", "NK", "Bcell", "Mono", "Gran")
referencePlatform      <- "IlluminaHumanMethylationEPIC"
estimateCellCountsPerc <- 1

# ====================================================================
# === PIPELINE (do not edit unless you are changing the pipeline) ====
# ====================================================================

# Phase 1: pre-processing. pipeline.preprocess validates every input,
# reads the IDATs, applies QC, and writes a LZ4_RA-compressed,
# bigmelon-compatible GDS file. The result list has gds_path, targets
# (samplesheet filtered to surviving samples), keepSamples, keepProbes.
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

# Phase 2: analysis on the GDS. Single handle for the whole block.
gds <- openfn.gds(res$gds_path, readonly = FALSE)

# Outlier detection on the RAW betas, BEFORE dasen normalisation:
# bigmelon::outlyx -> bigmelon::betas() -> raw `betas` node. Detecting
# outliers on un-normalised data flags samples whose technical
# artefacts are still visible; dasen() may otherwise mask them.
message("Detecting outliers")
outliers <- outlyx(gds, plot = FALSE, perc = outlyxPerc)
out <- outliers[which(outliers$outliers == "TRUE"), ]
write.table(out,
            file      = paste0("outliers_", datasetClass, ".txt"),
            quote     = FALSE,
            row.names = FALSE,
            col.names = TRUE,
            sep       = "\t")
mvout <- outliers[which(outliers$mv == "TRUE"), ]
write.table(mvout,
            file      = paste0("mv_outliers_", datasetClass, ".txt"),
            quote     = FALSE,
            row.names = FALSE,
            col.names = TRUE,
            sep       = "\t")

# Cache-aware normalisation: skip dasen if `normbetas` already exists
# and the caller did not request a forced re-normalisation.
if (forceRenorm || !("normbetas" %in% ls.gdsn(gds))) {
    message("Normalizing")
    if ("normbetas" %in% ls.gdsn(gds)) delete.gdsn(index.gdsn(gds, "normbetas"))
    add.gdsn(gds, "normbetas")
    dasen(gds, node = "normbetas")
} else {
    message("Reusing existing normbetas node (set forceRenorm = TRUE to redo)")
}

# PCA on normalised betas. method = "quick" is good enough for the
# customary cohort-level diagnostic; method = "sorted" is much slower.
# Plot to a per-dataset PDF so cohort identity shows in the filename
# rather than R's default `Rplots.pdf`.
message("Performing Principal Components Analysis")
pca <- prcomp(gds, node.name = "normbetas", method = "quick")
message("Plotting Principal Components")
pdf(paste0("pca_", datasetClass, ".pdf"))
plot(pca)
dev.off()

# Cell-type proportions (blood by default; see
# bigmelon::estimateCellCounts.gds for other compositeCellType values).
message("Estimating cell type proportions")
cells <- estimateCellCounts.gds(
    gds,
    gdPlatform        = gdsPlatform,
    bn                = "normbetas",
    perc              = estimateCellCountsPerc,
    compositeCellType = compositeCellType,
    cellTypes         = cellTypes,
    referencePlatform = referencePlatform)
write.table(cells,
            file      = paste0("cellTypes_", datasetClass, ".txt"),
            quote     = FALSE,
            row.names = FALSE,
            col.names = TRUE,
            sep       = "\t")
closefn.gds(gds)
