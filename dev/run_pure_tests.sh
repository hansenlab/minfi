#!/bin/bash
# SPDX-FileCopyrightText: Local development utility, not part of the minfi package
# SPDX-License-Identifier: Artistic-2.0
#
# Run ONLY the pure-logic unit tests (tests/testthat/test-pure-*.R).
# These tests do NOT load minfi -- the heavy Bioconductor dependency
# chain accounts for ~10s of wall time, dominated by `library(minfi)`.
# Pure tests source the fork's R/ helpers directly into the test scope
# (see helper-pure.R), so an R CMD INSTALL is also unnecessary; edits
# to R/ are picked up on the next run.
#
# Usage:
#     ilo bash dev/run_pure_tests.sh
#
# Steady-state wall time: ~2-3 s. Use for fast iteration on the
# small pure-logic helpers (.normalize_verbose, .guessArrayTypes,
# .alignProbeAddresses). For anything that exercises real Bioconductor
# classes (read.metharray's RGChannelSet plumbing, process.metharray's
# MethylSet/GDS output, the integration suite) use dev/run_tests.sh
# (--integration as needed).
set -e

R --no-save --quiet -e '
t0 <- Sys.time()
suppressPackageStartupMessages(library(testthat))
res <- testthat::test_dir("tests/testthat",
                          filter   = "pure",
                          reporter = "summary",
                          stop_on_failure = TRUE)
cat(sprintf("\nwall time: %.2fs\n",
            as.numeric(Sys.time() - t0, units = "secs")))
'
