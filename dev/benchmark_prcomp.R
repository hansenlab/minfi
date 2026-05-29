# SPDX-FileCopyrightText: Local development utility, not part of the minfi package
# SPDX-License-Identifier: Artistic-2.0
#
# Compares the two PCA methods bigmelon offers on a GDS file:
#   prcomp(gds, method = "quick")           # what pipeline.r uses today
#   prcomp(gds, method = "sorted",
#          parallel = 4)                    # the only parallelisable
#                                           # path in bigmelon
# bigmelon silently disables `parallel` when method = "quick", so the
# only way to actually use the cores it can dispatch is to switch
# methods. "quick" samples rows stochastically; "sorted" computes every
# row's variance, sorts, and picks the top perc. The two produce
# different PCs (sorted is deterministic + variance-biased; quick is
# stochastic and unbiased), so they are different operations -- this
# benchmark just answers "is sorted+parallel faster than quick+serial".

suppressPackageStartupMessages({
    library(bigmelon); library(gdsfmt)
})

args <- commandArgs(trailingOnly = TRUE)
N      <- if (length(args) >= 1) as.integer(args[1]) else 200L
n_loci <- if (length(args) >= 2) as.integer(args[2]) else 400000L
NCORES <- if (length(args) >= 3) as.integer(args[3]) else 4L
cat(sprintf("PCA benchmark: %d loci x %d samples, NCORES = %d\n",
            n_loci, N, NCORES))

source("dev/scratch_dir.R")
tmp <- .scratch_dir("pca_bench")
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

# Seed a GDS with a synthetic normbetas matrix. We need only the betas
# node + the bigmelon "paths" pointer so prcomp.gds.class can locate it.
gds_path <- file.path(tmp, "study.gds")
cat("Seeding GDS with synthetic normbetas matrix ...\n")
{
    set.seed(1L)
    b <- matrix(runif(n_loci * N, 0.001, 0.999), nrow = n_loci, ncol = N)
    g <- gdsfmt::createfn.gds(gds_path)
    gdsfmt::add.gdsn(g, "normbetas", val = b, storage = "double")
    # bigmelon's prcomp.gds.class doesn't need fData/pData/paths for
    # method = quick or sorted; just the named numeric node.
    gdsfmt::closefn.gds(g)
    rm(b); invisible(gc(full = TRUE, verbose = FALSE))
}

run <- function(label, fn) {
    gc(full = TRUE, verbose = FALSE)
    g <- openfn.gds(gds_path, readonly = FALSE)
    on.exit(closefn.gds(g), add = TRUE)
    t <- system.time(val <- fn(g))[["elapsed"]]
    cat(sprintf("  %-44s elapsed=%6.2fs   sdev[1:3]=%s\n",
                label, t, paste(round(val$sdev[seq_len(3L)], 4),
                                 collapse = ", ")))
    invisible(val)
}

cat("\n---- benchmarks ----\n")
quick_serial <- run("method='quick' (current pipeline.r)",
                    function(g) prcomp(g, node.name = "normbetas",
                                       method = "quick"))
quick_para   <- run("method='quick' parallel=N (silently disabled)",
                    function(g) prcomp(g, node.name = "normbetas",
                                       method = "quick", parallel = NCORES))
sorted_seri  <- run("method='sorted' (serial)",
                    function(g) prcomp(g, node.name = "normbetas",
                                       method = "sorted"))
sorted_para  <- run("method='sorted' parallel=N",
                    function(g) prcomp(g, node.name = "normbetas",
                                       method = "sorted", parallel = NCORES))

cat("\n---- summary ----\n")
cat("The sdev[1:3] values differ between 'quick' and 'sorted' because\n",
    "the two methods select different probe sets; this is expected.\n",
    sep = "")
