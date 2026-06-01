#!/bin/bash
# SPDX-FileCopyrightText: Local development utility, not part of the minfi package
# SPDX-License-Identifier: Artistic-2.0
#
# Install the fork to dev/scratch/rlib and run the testthat suite against it.
# dev/scratch/rlib is ephemeral inside the container, so the install is a no-op
# on repeat invocations unless removed.
#
# Usage:
#     ilo bash dev/run_tests.sh                    # pure + unit only (fast)
#     ilo bash dev/run_tests.sh --integration      # pure + unit + integration
#     ilo bash dev/run_tests.sh --integration-only # integration files only
#
# The --integration-only mode runs nothing but the test-integration-*.R
# files. CI uses it for the integration job, which `needs:` the fast job,
# so the pure + unit buckets are not re-run after they have already passed.
#
# Test buckets:
#   tests/testthat/test-pure-*.R         pure logic, no minfi load
#   tests/testthat/test-unit-*.R         mocked, needs minfi classes
#   tests/testthat/test-integration-*.R  real IDAT reads, GDS writes; ~1s each
#                                        and gated by MINFI_RUN_INTEGRATION=1
#
# The Bioc-devel container's GenomeInfoDb no longer exports Seqinfo as a
# class. The fork's NAMESPACE still has the upstream
# `importClassesFrom(GenomeInfoDb, Seqinfo)` line, so a direct install
# fails. The script copies the source to a temp dir and strips that one
# line before installing -- the real repo NAMESPACE is left untouched.
set -e

RUN_INTEGRATION=0
ONLY_INTEGRATION=0
for arg in "$@"; do
    case "$arg" in
        --integration|-i)   RUN_INTEGRATION=1 ;;
        --integration-only) RUN_INTEGRATION=1; ONLY_INTEGRATION=1 ;;
        *) echo "unknown arg: $arg" >&2; exit 2 ;;
    esac
done

mkdir -p dev/scratch/rlib

# dev/scratch/ is on the host, gitignored, and persisted across
# container invocations (the project dir is bind-mounted in). The
# install is conditional on three checks:
#   1. marker is absent  -> never installed
#   2. FORCE_REINSTALL=1 -> explicit override (e.g. after Containerfile
#                           or test scaffolding changes that mtime
#                           wouldn't catch)
#   3. any R/*.R, NAMESPACE, or DESCRIPTION newer than the marker
#                        -> source changed since last install
# Everything else (tests/, dev/, README, etc.) is irrelevant to the
# installed package contents, so editing them doesn't trigger a rebuild.
MARKER=dev/scratch/rlib/minfi/INSTALLED
REINSTALL_REASON=
if [ ! -f "$MARKER" ]; then
    REINSTALL_REASON="no existing install marker at $MARKER"
elif [ "${FORCE_REINSTALL:-0}" = "1" ]; then
    REINSTALL_REASON="FORCE_REINSTALL=1"
elif STALE=$(find R/ NAMESPACE DESCRIPTION -newer "$MARKER" -type f \
                 -print -quit 2>/dev/null) && [ -n "$STALE" ]; then
    REINSTALL_REASON="$STALE newer than install marker"
fi

if [ -n "$REINSTALL_REASON" ]; then
    echo "===== installing local fork into dev/scratch/rlib ($REINSTALL_REASON) =====" >&2
    SRC=/tmp/minfi_install_src
    rm -rf "$SRC"
    cp -aL . "$SRC"
    sed -i '/importClassesFrom(GenomeInfoDb, Seqinfo)/d' "$SRC/NAMESPACE"
    R CMD INSTALL -l dev/scratch/rlib --no-byte-compile --no-test-load \
        --no-help --no-html --no-multiarch \
        "$SRC" >&2
    touch "$MARKER"
else
    echo "===== install marker fresh; skipping reinstall =====" >&2
fi

# An empty filter runs every file; "integration" restricts test_dir to the
# test-integration-*.R files (the prefix that survives testthat stripping
# "test-" and ".R" from the file name).
TEST_FILTER=
if [ "$ONLY_INTEGRATION" = "1" ]; then
    export MINFI_RUN_INTEGRATION=1
    TEST_FILTER=integration
    echo "===== running testthat::test_dir (integration files only) =====" >&2
elif [ "$RUN_INTEGRATION" = "1" ]; then
    export MINFI_RUN_INTEGRATION=1
    echo "===== running testthat::test_dir (pure + unit + integration) =====" >&2
else
    echo "===== running testthat::test_dir (pure + unit -- pass --integration for full) =====" >&2
fi

MINFI_TEST_FILTER="$TEST_FILTER" \
R_LIBS_USER=dev/scratch/rlib R --no-save --quiet -e '
t0_total <- Sys.time()
suppressPackageStartupMessages({
    library(minfi)
})
t0_tests <- Sys.time()
filter <- Sys.getenv("MINFI_TEST_FILTER")
res <- testthat::test_dir("tests/testthat", reporter = "summary",
                          filter = if (nzchar(filter)) filter else NULL,
                          stop_on_failure = TRUE)
load_secs <- as.numeric(t0_tests - t0_total, units = "secs")
test_secs <- as.numeric(Sys.time() - t0_tests, units = "secs")
cat(sprintf("\nlibrary(minfi) load: %.2fs\ntestthat::test_dir: %.2fs\nR-side total: %.2fs\n",
            load_secs, test_secs, load_secs + test_secs))
'
