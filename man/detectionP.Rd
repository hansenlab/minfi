\name{detectionP}
\alias{detectionP}
\title{
  Detection p-values for all probed genomic positions.
}
\description{
  This function identifies failed positions defined as both the methylated and unmethylated channel reporting background signal levels.
}
\usage{
detectionP(rgSet, type = "m+u", verbose = 0L, BPPARAM = SerialParam())
}
\arguments{
  \item{rgSet}{An \code{RGChannelSet}.}
  \item{type}{How to calculate p-values. Only \code{m+u} is currently implemented (See details).}
  \item{verbose}{Verbosity level. Integer \code{0L}/\code{1L}/\code{2L} or
    logical (\code{FALSE} -> \code{0L}, \code{TRUE} -> \code{1L}). At
    \code{2L} the function emits master-side progress lines every chunk of
    samples as it computes per-column detection p-values, so long parallel
    runs always show activity.}
  \item{BPPARAM}{A \code{\link[BiocParallel]{BiocParallelParam}} instance
    controlling how the per-sample columns of the detection-p-value matrix
    are computed. Defaults to \code{\link[BiocParallel]{SerialParam}}, which
    takes a hand-optimised single-process path that is itself ~10\% faster
    than the upstream Bioconductor matrix method on typical cohorts (the
    speedup comes from pre-computed integer row positions, replacing the
    per-sample character-name lookups in the original code).

    Passing \code{\link[BiocParallel]{MulticoreParam}} parallelises the
    per-column loop, but be aware that the wall-clock benefit is modest:
    each per-sample result is a long (\code{~500K-element}) double vector
    that has to be returned through the worker-to-master pipe, and the
    per-result IPC cost is large relative to the per-column compute.
    Empirically the parallel path roughly matches the serial path on
    cohorts up to N=500; for true per-IDAT parallelism on large cohorts
    use \code{process.metharray()}, which folds detection-p computation
    into the parallel IDAT-read worker (where the result is reduced
    to its final size before being shipped back).}
}
\details{

  A detection p-value is returned for every genomic position in every sample. Small
  p-values indicate a good position. Positions with non-significant p-values
  (typically >0.01) should not be trusted.

  The \code{m+u} method compares the total DNA signal (Methylated +
  Unmethylated) for each position to the background signal level. The
  background is estimated using negative control positions, assuming a
  normal distribution. Calculations are performed on the original
  (non-log) scale.

  This function is different from the detection routine in Genome Studio.
}
\value{
A matrix with detection p-values.
}
\author{
Martin Aryee \email{aryee@jhu.edu}.
}
\examples{
if (require(minfiData)) {
  detP <- detectionP(RGsetEx.sub)
  failed <- detP>0.01
  colMeans(failed) # Fraction of failed positions per sample
  sum(rowMeans(failed)>0.5) # How many positions failed in >50% of samples?
}
}
