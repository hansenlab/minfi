# SPDX-FileCopyrightText: Local development utility, not part of the minfi package
# SPDX-License-Identifier: Artistic-2.0
#
# Shared helper for dev-script scratch directories. Sourced from each
# dev/*.R that creates a scratch dir; gives:
#
#   tmp <- .scratch_dir("bench_idats")   # cleans any previous "bench_idats_*"
#                                        # then creates a fresh one and
#                                        # returns its path
#
# The cleanup-at-start half is defence-in-depth: every dev script also
# uses `on.exit(unlink(tmp, recursive = TRUE), add = TRUE)` to clean up
# on normal exit. The cleanup-at-start matters when a previous run was
# killed before reaching its on.exit (OOM, ^C with SIGKILL, container
# teardown). Without it, scratch dirs accumulate until disk fills up.
#
# Scratch root defaults to tempdir() (tmpfs / RAM-backed; cleaned when
# the container exits). Set BENCH_SCRATCH=dev/scratch to spill to host
# disk -- this is the persistent path, where cleanup-at-start does the
# real work.

.scratch_dir <- function(prefix,
                         root = Sys.getenv("BENCH_SCRATCH",
                                           unset = tempdir())) {
    if (!nzchar(prefix) || grepl("[/\\]", prefix)) {
        stop(".scratch_dir(prefix=): prefix must be a non-empty file-safe ",
             "tag (no slashes), got: ", deparse(prefix))
    }
    root <- normalizePath(root, mustWork = TRUE)
    prev <- list.files(root,
                       pattern = paste0("^", prefix, "_"),
                       full.names = TRUE)
    if (length(prev)) unlink(prev, recursive = TRUE)
    tmp <- tempfile(paste0(prefix, "_"), tmpdir = root)
    dir.create(tmp)
    tmp
}
