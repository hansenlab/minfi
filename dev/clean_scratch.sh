#!/bin/bash
# SPDX-FileCopyrightText: Local development utility, not part of the minfi package
# SPDX-License-Identifier: Artistic-2.0
#
# Wipe dev/scratch/ EXCEPT the persistent install/output state. Useful
# when scratch has accumulated old benchmark outputs and dev script
# cleanup-at-start hasn't fired (e.g. you haven't re-run the script).
#
# Usage:
#     bash dev/clean_scratch.sh            # show what would be deleted
#     bash dev/clean_scratch.sh --apply    # actually delete
#
# Preserves: rlib/ (fork install), pipeline_e2e/ (latest E2E outputs),
# coverage.rds (latest coverage object). Everything else under
# dev/scratch/ is fair game.
set -e

KEEP=(rlib pipeline_e2e coverage.rds)
APPLY=0
for arg in "$@"; do
    case "$arg" in
        --apply|-y) APPLY=1 ;;
        *) echo "unknown arg: $arg" >&2; exit 2 ;;
    esac
done

SCRATCH=dev/scratch
if [ ! -d "$SCRATCH" ]; then
    echo "$SCRATCH does not exist; nothing to do."
    exit 0
fi

# Build a list of entries to delete (everything not in $KEEP).
mapfile -t TARGETS < <(
    find "$SCRATCH" -maxdepth 1 -mindepth 1 \
        $(printf '! -name %q ' "${KEEP[@]}") -print
)

if [ ${#TARGETS[@]} -eq 0 ]; then
    echo "$SCRATCH already clean (only ${KEEP[*]} present)."
    exit 0
fi

echo "Would delete the following from $SCRATCH:"
for t in "${TARGETS[@]}"; do
    size=$(du -sh "$t" 2>/dev/null | cut -f1)
    echo "  $size  $t"
done
echo
echo "Preserving: ${KEEP[*]}"

if [ "$APPLY" = "0" ]; then
    echo
    echo "(dry run; pass --apply to actually delete)"
    exit 0
fi

echo
echo "Deleting ..."
for t in "${TARGETS[@]}"; do
    rm -rf "$t"
done
echo "Done."
df -h dev/scratch 2>/dev/null | head -2
