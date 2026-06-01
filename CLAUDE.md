# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this repo is

This is the `sebhoss/minfi` fork of the Bioconductor minfi package. The fork's value-add lives in two files:

- `R/read.meth.R` — extends upstream `read.metharray()` / `read.metharray.exp()` with a `BPPARAM` argument for parallel IDAT reading and an integer-indexed assembly hot path.
- `R/read.meth.streaming.R` — defines two fused-pipeline functions:
  - `process.metharray()` does `read.metharray + detectionP + preprocessRaw + (es2gds | MethylSet wrap)` in one per-sample pass. Layout is selected via `layout = c("gds", "methylset")`; both are still supported but the GDS path is the one the shipped pipeline uses and the one user docs lead with.
  - `process.metharray.exp()` is the experiment-level wrapper (mirrors `read.metharray.exp`): takes a samplesheet + `base` dir + annotation package, loads the annotation, derives sex-chromosome probe drops, and calls `process.metharray(..., layout = "gds")`.
- `R/pipeline.preprocess.R` — defines the user-facing `pipeline.preprocess()` (exported) plus internal `.validateArgs()` that the pure tests target. `.validateArgs` validates every input (types, ranges, file existence, annotation-package availability, samplesheet structure, IDAT presence, cross-reactive CSV structure) before any IDAT byte is read. Type checks use base R's `stopifnot()` with named expressions (idiomatic since R 4.0); value-bearing errors (path missing, samplesheet malformed, ...) use inline `stop(sprintf(...))` so the offending value appears in the message. The `.check_annotation` argument is injectable so the pure tests can stub it (a real annotation-package `requireNamespace` transitively loads minfi). `pipeline.preprocess` composes `.validateArgs` + `process.metharray.exp` and returns the result the shipped `pipeline.r` plugs into.

Everything else under `R/` is upstream minfi code, largely untouched. The README is the user-facing entry point; read it once to understand the fork's vocabulary before changing anything user-visible.

## Running anything

This machine does **not have R installed locally**. All R / R CMD / Rscript commands must run inside the `ilo` container defined by `dev/Containerfile`. Invoke any R command as:

```
ilo bash -c '<COMMAND>'
```

For long-running tests/benchmarks always wrap with `nice -n 19 ionice -c 3` — the maintainer has had OOM/crash issues running large IDAT cohorts; this prevents them. Use `BENCH_SCRATCH=dev/scratch` to keep scratch IDAT symlinks on disk instead of tmpfs (which is RAM-backed and can be filled up):

```
nice -n 19 ionice -c 3 ilo bash -c 'BENCH_SCRATCH=dev/scratch Rscript dev/<script>.R'
```

### Scratch directories + automatic cleanup

Every dev script that fabricates IDAT fixtures sources `dev/scratch_dir.R` and calls `.scratch_dir("<prefix>")` to create its scratch dir. The helper does **two** things:

1. **Cleanup-at-start**: deletes any `<prefix>_*` dirs left over from previous runs of this script. Defends against accumulation when a previous run was killed (OOM, ^C, container teardown) before reaching its `on.exit` handler.
2. **Fresh allocation**: creates a unique `<prefix>_<random>` dir under `$BENCH_SCRATCH` (default `tempdir()` = tmpfs).

Each script also still calls `on.exit(unlink(tmp, recursive = TRUE), add = TRUE)` for normal-exit cleanup. So scratch dirs are belt-and-suspenders self-managing: cleaned both on every successful exit AND at the next script start.

If `dev/scratch/` ever fills up (e.g. you Ctrl+C'd a benchmark, then forgot to re-run it), nuke everything except the persistent install/output state:

```
bash dev/clean_scratch.sh           # dry-run; prints what would be deleted
bash dev/clean_scratch.sh --apply   # actually delete (preserves rlib, pipeline_e2e, coverage.rds)
```

The container has minfi (upstream) pre-installed. Dev scripts source the fork's `R/*.R` files into a fresh env whose parent is `asNamespace("minfi")` so the fork's helpers and the installed minfi's exports coexist; **always source `R/zzz.R` before `R/read.meth.R` and `R/read.meth.streaming.R`** because the latter two depend on `.normalize_verbose()` and `.bpmapply_with_progress()` defined in zzz.R.

## Dev scripts (all under `dev/`)

| Script | Purpose |
|---|---|
| `smoke_test.R` | Sanity: fork's `read.metharray` output is byte-identical to upstream on minfiData IDATs. Always run after touching `R/read.meth.R`. |
| `audit_streaming.R` | 67 checks on `process.metharray()`: manifest invariants, byte-identical output, MethylSet plumbing, each QC arg path, multi-version helper unit test. Runs against both 450k and EPIC. Always run after touching `R/read.meth.streaming.R`. |
| `equiv_test_streaming.R` | Older equivalence test that compares `process.metharray()`'s GDS against `es2gds(preprocessRaw(read.metharray()))`. `audit_streaming.R` is more thorough. |
| `benchmark.R` | `read.metharray()` only: upstream serial vs fork serial/parallel. |
| `benchmark_streaming.R` | End-to-end: upstream pipeline vs fork's `process.metharray()` with QC args. |
| `benchmark_pipeline.R` | Two micro-benchmarks (collapsed probe filter, vectorised M-values). |
| `verbose_demo.R` | Side-by-side `verbose = 0L/1L/2L` output. Useful when changing verbosity. |
| `normalize_once_demo.R` | Demonstrates the "normalise once via GDS, re-analyse many times" pattern. |
| `profile.R` | Per-phase timing inside the legacy reader. |

## Verification workflow

After any change to `R/read.meth.R` or `R/read.meth.streaming.R`:

```
nice -n 19 ionice -c 3 ilo bash -c 'BENCH_SCRATCH=dev/scratch Rscript dev/smoke_test.R'
nice -n 19 ionice -c 3 ilo bash -c 'BENCH_SCRATCH=dev/scratch Rscript dev/audit_streaming.R'
```

The shipped testthat suite under `tests/testthat/` is split into three buckets by speed:

| Bucket | Filename pattern | Loads minfi? | Wall time | What it covers |
|---|---|---|---|---|
| **Pure** | `test-pure-*.R` | no | **~1.5 s** | `.normalize_verbose`, `.guessArrayTypes`, `.alignProbeAddresses` — pure-base-R helpers |
| **Unit** | `test-unit-*.R` | yes | ~15 s | Mocked `read.metharray` mixed-cohort test (needs real minfi classes) |
| **Integration** | `test-integration-*.R` | yes | ~6 min | Real minfiData IDAT reads, GDS writes, `dasen`, etc.; gated by `MINFI_RUN_INTEGRATION=1` |

Three runners, picked by what you're iterating on:

```
ilo bash dev/run_pure_tests.sh                # ~1.5 s; pure-logic helpers only
ilo bash dev/run_tests.sh                     # ~15 s; pure + unit, integration skipped
ilo bash dev/run_tests.sh --integration       # ~6 min; everything
ilo bash dev/run_tests.sh --integration-only  # integration files only (no pure/unit)
```

`--integration-only` exists for the CI `test-integration` job, which `needs:` the fast `test-fast` job: integration runs only after pure + unit pass, and the fast buckets are not re-run. It filters `test_dir` to the `test-integration-*.R` files.

`dev/run_tests.sh` installs the fork to `dev/scratch/rlib/` (host-mounted, persists across container invocations; first install pays ~2 min, subsequent runs skip via the `INSTALLED` marker). Set `FORCE_REINSTALL=1` after editing `R/`. The pure runner doesn't install anything — it sources `R/utils.R` + `R/zzz.R` + `R/read.meth.R` + `R/read.meth.streaming.R` into the test scope via `helper-pure.R`, so edits to those files are picked up instantly.

Coverage (`dev/run_coverage.sh`) always sets `MINFI_RUN_INTEGRATION=1` and runs the full suite (covr instruments + loads the package, so library-load cost is paid anyway).

### Linting

The CI `lint` job runs `lintr::lint_dir("R")` over the whole `R/` tree. The linter configuration lives in the repo-root `.lintr` file (read automatically), not inlined in the workflow: defaults plus `line_length_linter(120L)`, with `object_usage_linter` and `object_name_linter` disabled (the latter because minfi's public API is camelCase/dotted.case by design). `lintr` is preinstalled in the dev container, so `ilo bash -c 'Rscript -e "print(lintr::lint_dir(\"R\"))"'` works without an extra install. Note: because the whole tree is linted, merging upstream minfi can surface lints in untouched files — re-run `styler` (a one-off formatter, not part of the toolchain) on any such files to reconform them.

### Fastest iteration loop (interactive)

For heavy R/ iteration, the per-invocation `library(minfi)` cost (~10 s) is wasted work. The fastest loop is a persistent R session:

```
ilo shell                           # enter the container once
$ R                                 # one-time R startup
> .libPaths("dev/scratch/rlib")     # pick up the fork install
> library(minfi)                    # one-time ~10 s
> testthat::test_dir("tests/testthat")        # ~4 s per run
> # ... edit R/ files ...
> devtools::load_all(".")                     # reload source without reinstall
> testthat::test_dir("tests/testthat")        # ~4 s
```

`devtools::load_all(".")` re-sources `R/` into a live minfi namespace without going through `R CMD INSTALL` — sub-second for typical edits. This is the standard R-dev loop; it just happens once-per-session inside `ilo shell`.

For performance claims in the README, re-run `dev/benchmark.R` and `dev/benchmark_streaming.R` and update the tables.

## Architecture notes worth knowing up front

- **Fork identification (root cause of the original user bug report):** Upstream Bioc minfi devel is at 1.59.0; this fork's `DESCRIPTION` sets Version to `1.59.0.9000` so version comparisons can never silently downgrade an installed fork to upstream. `R/zzz.R`'s `.onAttach` prints a banner on `library(minfi)` to make fork-vs-upstream identity obvious. **Never let the fork version drop below upstream devel.** When upstream bumps to 1.60.0, this fork should bump to 1.60.0.9000.
- **Integer-indexed worker hot path:** Both `read.metharray()` and `process.metharray()` pre-compute integer position arrays (`match(address, refAddr)`) once in master and pass them to workers via `MoreArgs`. Workers never do character-based row lookups. This is the dominant perf win versus upstream (~11×). Don't accidentally re-introduce `Quants[address, "Mean"]`-style character indexing.
- **Multi-version dispatch is always on:** `process.metharray()` runs a parallel header pre-pass (`readIDAT(f, what = "nSNPsRead")`) on every IDAT to detect distinct probe counts. For uniform cohorts the multi-version dispatch degenerates to a list-of-one, costing essentially nothing; for mixed cohorts (e.g. early-access vs final-release EPIC) each worker gets a per-version index table. There is no `force = TRUE` argument — the auto-detection makes it unnecessary.
- **`verbose` is an integer:** `0L` silent, `1L` phase summaries + per-sample worker lines, `2L` adds master-side progress lines (every chunk of `bpnworkers(BPPARAM) * 4` samples) so long parallel runs always show activity. Legacy `TRUE`/`FALSE` is accepted via `.normalize_verbose()`. The chunked-progress dispatch lives in `.bpmapply_with_progress()` in `R/zzz.R`.
- **QC args fold the whole post-processing dance into the read pass.** `process.metharray()`'s `drop_probes` / `sample_detP_threshold` / `probe_detP_threshold` apply filtering while the matrices are still in master's RAM, so the GDS file is written once at its final post-QC size rather than written-then-rewritten. Don't move this back outside the function.
- **`R/read.meth2.R` is dead code.** Unfinished alternative implementation (`read.metharray2`), never exported, never called. Don't bring it back into the live code paths.

## Project-specific rules

- **`pipeline.r` is the entire shippable example pipeline.** Single file at the repo root, not in `.Rbuildignore`. Structured as a CONFIG block (every per-study setting declared as an ordinary R variable) followed by a PIPELINE block (`library(minfi); library(bigmelon); res <- pipeline.preprocess(arg = arg, ...);` then dataset-specific analysis — outlyx → dasen → PCA → cell-type composition → output writes). **To add a new pipeline (`pipelineN.r`)**: copy `pipeline.r`, edit the CONFIG block, swap the analysis section. There is no separate config file, no `source()` of other scaffolding, no `PIPELINE_CONFIG` env var indirection.
- **Internal-only files** (NOT shipped, NOT user-facing): `review.md`, `CLAUDE.md`, and the entire `dev/` directory. Don't name these in shipped source (`R/`, `man/`, `NAMESPACE`, `DESCRIPTION`) or in the README. The `.Rbuildignore` excludes them from the package tarball.
- **REUSE / SPDX headers:** dev/ files carry `SPDX-FileCopyrightText` + `SPDX-License-Identifier: Artistic-2.0` headers. Keep that pattern when adding new ones.
- **No emojis** in committed files unless explicitly requested.

## Container details

- `dev/Containerfile` is based on `docker.io/bioconductor/bioconductor_docker:devel` and pre-installs every Bioc dependency the test scripts need (minfi, minfiData, minfiDataEPIC, bigmelon, illuminaio, BiocParallel, etc.).
- The container build takes ~30 min cold (BiocManager installs); afterwards `ilo` reuses the cached image.
- Inside the container the project is mounted at the same absolute path as on host (`/var/home/seb/git/github.com/hansenlab/minfi`). The container has no write access to `~`; use `/tmp` or `dev/scratch` for scratch output.
