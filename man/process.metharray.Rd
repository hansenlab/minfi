\name{process.metharray}
\alias{process.metharray}
\title{
  Read IDAT files and produce preprocessed methylation data in one fused
  pass.
}
\description{
  Fuses \code{\link{read.metharray}}, \code{\link{detectionP}},
  \code{\link{preprocessRaw}} and (for \code{layout = "gds"})
  \code{\link[bigmelon]{es2gds}} into a single per-sample pass. The full
  \code{RGChannelSet} and the intermediate \code{MethylSet} are never built
  in master memory; each worker reads one IDAT pair, computes its
  detection p-values and methylated / unmethylated intensity columns, and
  the master assembles the chosen output container (a bigmelon-compatible
  GDS file, or an in-memory \code{MethylSet}).
}
\usage{
process.metharray(basenames, gds_path = NULL, pData = NULL,
                  drop_probes = NULL,
                  sample_detP_threshold = NULL,
                  probe_detP_threshold = NULL,
                  layout = c("gds", "methylset"),
                  compress = "LZ4_RA",
                  verbose = 0L,
                  BPPARAM = SerialParam())
}
\arguments{
  \item{basenames}{The basenames of the IDAT files (no \code{_Grn.idat} /
    \code{_Red.idat} suffix).}
  \item{gds_path}{Output path for the GDS file. Required when
    \code{layout = "gds"}; ignored otherwise.}
  \item{pData}{Optional \code{data.frame} / \code{DataFrame} of sample
    metadata (one row per basename, in the same order). Written into the
    GDS \code{pData} node and re-indexed by \code{keepSamples} if sample
    QC drops anything.}
  \item{drop_probes}{Character vector of CpG names to skip at compute time
    (e.g. sex-chromosome and cross-reactive probes). Workers do not waste
    cycles on dropped probes; the returned matrices contain only kept
    probes.}
  \item{sample_detP_threshold}{Optional numeric in \code{(0, 1)}. Drops
    any sample whose \code{colMeans(detP) >= threshold} before the GDS
    write. The result list's \code{keepSamples} component reports which
    samples survived.}
  \item{probe_detP_threshold}{Optional numeric in \code{(0, 1)}. Drops any
    probe where at least one surviving sample has \code{detP >= threshold}.
    \code{keepProbes} reports the mask.}
  \item{layout}{Either \code{"gds"} (write a bigmelon-compatible GDS file
    to \code{gds_path}) or \code{"methylset"} (return a minfi
    \code{MethylSet} in memory). See Details.}
  \item{compress}{Compression mode for the GDS bulk-numeric nodes
    (\code{betas}, \code{methylated}, \code{unmethylated}, \code{pvals}).
    Default \code{"LZ4_RA"} (LZ4 with random access) trades minimal CPU
    for ~2-4x disk savings on typical methylation matrices, and
    bigmelon's downstream tooling reads compressed nodes transparently.
    Pass \code{""} for no compression, or any other valid \code{gdsfmt}
    code (\code{"ZIP_RA"}, \code{"LZMA_RA"}, ...) as needed. Ignored when
    \code{layout = "methylset"}.}
  \item{verbose}{Verbosity level. Integer \code{0L}/\code{1L}/\code{2L} or
    logical (\code{FALSE} -> \code{0L}, \code{TRUE} -> \code{1L}).
    \code{0L} silent; \code{1L} prints phase summaries and per-sample
    worker messages; \code{2L} adds master-side progress lines every
    chunk so long parallel runs always show activity.}
  \item{BPPARAM}{A \code{\link[BiocParallel]{BiocParallelParam}} instance.
    Defaults to \code{SerialParam()}; pass e.g.
    \code{\link[BiocParallel]{MulticoreParam}(4)} to parallelise.}
}
\details{
  \strong{Mixed probe-count cohorts.} The function always does a quick
  parallel header-only pre-pass of every IDAT to learn its probe count.
  When the cohort contains more than one distinct probe count (e.g.
  early-access and final-release EPIC IDATs side-by-side) the output is
  restricted to addresses present in every version's IDAT, and each worker
  dispatches to the right per-version index table. Uniform cohorts incur
  no measurable overhead from the pre-pass.

  \strong{GDS layout (\code{layout = "gds"}).} Writes a GDS file to
  \code{gds_path} with the same node layout
  \code{bigmelon::es2gds(preprocessRaw(read.metharray(...)))} produces, so
  downstream bigmelon functions (\code{outlyx}, \code{dasen},
  \code{prcomp.gds}, \code{estimateCellCounts.gds}) consume it unchanged.
  Nodes: \code{betas}, \code{methylated}, \code{unmethylated},
  \code{pvals}, \code{fData}, \code{pData}, \code{history}, \code{paths}.

  \strong{MethylSet layout (\code{layout = "methylset"}).} Returns an
  in-memory \code{MethylSet} identical to
  \code{preprocessRaw(read.metharray(...))} but built in one fused pass.
  Detection p-values and the QC masks are attached as
  \code{metadata(out)$detP}, \code{metadata(out)$keepSamples},
  \code{metadata(out)$keepProbes}.
}
\value{
  When \code{layout = "gds"}, invisibly returns a list with \code{gds_path},
  \code{keepSamples}, \code{keepProbes}.
  When \code{layout = "methylset"}, returns a \code{MethylSet}.
}
\author{
  Sebastian Hoss, with assistance from Claude (Anthropic AI).
}
\seealso{
  \code{\link{read.metharray}} for the raw IDAT reader (returns an
  \code{RGChannelSet} without preprocessing or QC),
  \code{\link[bigmelon]{es2gds}} for the upstream GDS builder.
}
