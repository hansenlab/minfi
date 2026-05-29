#!/bin/bash
# SPDX-FileCopyrightText: Local development utility, not part of the minfi package
# SPDX-License-Identifier: Artistic-2.0
#
# Measure testthat coverage for the fork's value-add files via covr.
#
# Usage:
#     ilo bash dev/run_coverage.sh
#
# Outputs:
#     - Per-file percentage summary to stdout
#     - Zero-coverage line list for R/read.meth.R + R/read.meth.streaming.R
#     - dev/scratch/coverage.rds with the full coverage object so subsequent
#       runs can `readRDS()` it without re-instrumenting.
#
# Same Bioc-devel Seqinfo workaround as run_tests.sh / setup_e2e.sh:
# strips the `importClassesFrom(GenomeInfoDb, Seqinfo)` line from a
# source copy before covr installs the instrumented package.
set -e

SRC=/tmp/minfi_cov_src
rm -rf "$SRC"
cp -aL . "$SRC"
sed -i '/importClassesFrom(GenomeInfoDb, Seqinfo)/d' "$SRC/NAMESPACE"

mkdir -p dev/scratch

# Coverage must exercise the integration paths: the bulk of the
# uncovered-by-unit lines live behind real IDAT reads.
export MINFI_RUN_INTEGRATION=1

R --no-save --quiet -e '
suppressPackageStartupMessages({
    library(covr)
})
src <- "/tmp/minfi_cov_src"
# Use type = "none" + explicit code so coverage measures exactly the
# fork testthat suite, not any other test driver that might end up
# under tests in future.
cov <- covr::package_coverage(
    path = src,
    type = "none",
    code = sprintf(
        "testthat::test_dir(\"%s/tests/testthat\", stop_on_failure = TRUE, reporter = \"summary\")",
        src),
    quiet = TRUE,
    relative_path = src)
saveRDS(cov, "dev/scratch/coverage.rds")

cat("\n========= per-file coverage =========\n")
print(cov)

# Focus on the fork-specific files we want at 100%.
focus_files <- c("R/read.meth.R", "R/read.meth.streaming.R", "R/zzz.R")
tally <- covr::tally_coverage(cov, by = "line")
cat("\n========= per-line tally (focus files) =========\n")
focus <- tally[tally$filename %in% focus_files, ]
agg <- aggregate(value ~ filename, data = focus,
                 FUN = function(v) c(total = length(v),
                                     hit = sum(v > 0),
                                     pct = round(100 * sum(v > 0) / length(v), 2)))
print(agg)

cat("\n========= zero-coverage lines (focus files) =========\n")
zc <- covr::zero_coverage(cov)
cat("(columns: ", paste(names(zc), collapse = ", "), ")\n", sep = "")
zc_focus <- zc[zc$filename %in% focus_files, , drop = FALSE]
if (nrow(zc_focus) == 0L) {
    cat("(none -- 100% covered)\n")
} else {
    for (i in seq_len(nrow(zc_focus))) {
        ln_col <- if ("line" %in% names(zc_focus)) "line"
                  else if ("first_line" %in% names(zc_focus)) "first_line"
                  else NA_character_
        cat(sprintf("  %s:%s\n",
                    zc_focus$filename[i],
                    zc_focus[[ln_col]][i]))
    }
}
' 2>&1
