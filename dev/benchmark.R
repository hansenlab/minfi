# Benchmarks the optimised read.metharray against the released one in the
# image.  Uses hardlinks of the 6 minfiData 450k IDATs to fabricate N
# synthetic samples — fine for benchmarking I/O + parsing + matrix assembly,
# which is what we're measuring.

suppressPackageStartupMessages({
    library(minfi)
    library(minfiData)
    library(BiocParallel)
    library(DelayedArray)
    library(illuminaio)
})

# Pull in the modified version under a new name so we can call both
# implementations side-by-side in the same R session.
local_env <- new.env(parent = asNamespace("minfi"))
sys.source("R/zzz.R",       envir = local_env)
    sys.source("R/read.meth.R", envir = local_env)
read.metharray.new <- local_env$read.metharray
read.metharray.old <- minfi::read.metharray

args <- commandArgs(trailingOnly = TRUE)
N <- if (length(args) >= 1) as.integer(args[1]) else 100L
NCORES <- if (length(args) >= 2) as.integer(args[2]) else
    max(1L, parallel::detectCores() - 1L)
cat(sprintf("Benchmark: N=%d samples, NCORES=%d\n", N, NCORES))

src_dir <- system.file("extdata", package = "minfiData")
src_basenames <- sub("_Grn\\.idat$", "",
    list.files(src_dir, pattern = "_Grn\\.idat$",
               recursive = TRUE, full.names = TRUE))

source("dev/scratch_dir.R")
tmp <- .scratch_dir("bench_idats")
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
cat("Scratch directory:", tmp, "\n")

# Symlink each (Grn, Red) pair under a unique basename. Symlinks avoid
# copying gigabytes around just to rename files; hardlinks would be ideal
# but extdata and /tmp may live on different filesystems.
fabricated <- character(N)
for (i in seq_len(N)) {
    src <- src_basenames[[((i - 1L) %% length(src_basenames)) + 1L]]
    dst <- file.path(tmp, sprintf("sample_%06d", i))
    file.symlink(paste0(src, "_Grn.idat"), paste0(dst, "_Grn.idat"))
    file.symlink(paste0(src, "_Red.idat"), paste0(dst, "_Red.idat"))
    fabricated[i] <- dst
}

# Drop FS cache effects by reading once before timing (warm cache for both).
invisible(read.metharray.old(fabricated[seq_len(min(N, 4L))], verbose = FALSE))

run <- function(label, fn, ...) {
    gc(full = TRUE, verbose = FALSE)
    t <- system.time(rg <- fn(fabricated, ...))
    cat(sprintf("%-40s  elapsed=%6.2fs  user=%6.2fs  sys=%5.2fs  dim=%dx%d\n",
                label, t[["elapsed"]], t[["user.self"]], t[["sys.self"]],
                nrow(rg), ncol(rg)))
    invisible(rg)
}

cat("---- benchmarks ----\n")
rg1 <- run("old (released, serial)",       read.metharray.old)
rg2 <- run("new (optimised, serial)",      read.metharray.new,
           BPPARAM = SerialParam())
rg3 <- run(sprintf("new (optimised, MulticoreParam(%d))", NCORES),
           read.metharray.new,
           BPPARAM = MulticoreParam(workers = NCORES))
rg4 <- run(sprintf("new (optimised, MulticoreParam(%d,tasks=%d))", NCORES, NCORES),
           read.metharray.new,
           BPPARAM = MulticoreParam(workers = NCORES, tasks = NCORES))

# Sanity: all three produce equivalent matrices.
stopifnot(identical(dim(rg1), dim(rg2)))
stopifnot(identical(dim(rg1), dim(rg3)))
stopifnot(identical(getGreen(rg1), getGreen(rg2)))
stopifnot(identical(getRed(rg1),   getRed(rg2)))
stopifnot(identical(getGreen(rg1), getGreen(rg3)))
stopifnot(identical(getRed(rg1),   getRed(rg3)))
stopifnot(identical(getGreen(rg1), getGreen(rg4)))
stopifnot(identical(getRed(rg1),   getRed(rg4)))
cat("PASS: all versions produce identical Red/Green matrices\n")
