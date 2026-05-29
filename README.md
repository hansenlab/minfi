# R package: minfi (sebhoss fork)

This is a **fork** of the Bioconductor package [minfi](http://bioconductor.org/packages/devel/bioc/html/minfi.html), maintained at <https://github.com/sebhoss/minfi>. It contains the same analysis tools as the upstream package plus a faster, parallel-capable IDAT reader and a new fused-pipeline function designed for cohorts of hundreds to thousands of samples.

> **Notice.** The fork-specific changes in this repository — the parallel IDAT reader, the pipeline optimisations, and this documentation — were prepared with the help of [Claude](https://claude.ai/) (Anthropic's AI assistant) acting under the maintainer's direction. The code has been benchmarked for correctness against upstream minfi (outputs are byte-identical), but it has not yet been independently peer-reviewed. Please report any issue you observe at <https://github.com/sebhoss/minfi/issues>.

## What's different from upstream minfi

- **`pipeline.preprocess()`** is the high-level "args in, GDS out" entry point. Takes the inputs every methylation pipeline needs (data directory, samplesheet pattern, annotation package, QC thresholds, ...) as ordinary named arguments, validates each one (types, ranges, file existence, annotation-package availability, samplesheet structure, IDAT presence, ...), and produces a QC'd, LZ4_RA-compressed, [bigmelon](https://bioconductor.org/packages/release/bioc/html/bigmelon.html)-compatible GDS file. The shipped single-file `pipeline.r` is a worked example.
- **`process.metharray.exp()`** is the experiment-level wrapper that `pipeline.preprocess` calls. Takes a samplesheet + `base` directory + annotation package and produces the same GDS in a single fused pass. Mirrors upstream's `read.metharray.exp()` but goes all the way to the analysis-ready container.
- **`process.metharray()`** is the lower-level fused reader the above wraps. Reads IDATs, computes detection p-values, computes methylated/unmethylated signals (i.e. it does `preprocessRaw()` for you), applies QC filters, and writes a GDS file — all in one per-sample pass with bounded memory regardless of cohort size. Also offers `layout = "methylset"` for advanced users whose downstream is minfi-only (no bigmelon).
- **Integrated QC.** Both functions accept `drop_probes`, `sample_detP_threshold`, and `probe_detP_threshold` to apply filtering *during* the read pass instead of as a separate expensive post-processing step.
- **Parallel IDAT reading.** `read.metharray()` and `read.metharray.exp()` (the upstream API) now accept a new `BPPARAM` argument. Pass `MulticoreParam(workers = N)` to read N IDAT files in parallel.
- **Verbosity levels.** `verbose` now accepts `0L` / `1L` / `2L` (silent / phase summaries / periodic master-side progress lines). The traditional `TRUE` / `FALSE` still works (`FALSE` → `0L`, `TRUE` → `1L`).
- **Auto-detected mixed cohorts.** Same array type with different probe counts (e.g. early-access vs final-release EPIC) is detected and handled automatically — no `force = TRUE` argument needed.
- **Up to ~12× faster end-to-end** on the typical IDAT-to-analysable-data workflow. See benchmarks.

## Benchmark

All timings on a 16-core Linux box with `MulticoreParam(workers = 4)`. *Upstream* is the released Bioconductor minfi package (current devel: 1.59.0); *this fork* is the same workflow using `process.metharray()` (what `pipeline.preprocess` and `process.metharray.exp` both call). Outputs are equivalence-verified before timings are reported.

Full IDAT → fully-QC'd GDS pipeline: `read.metharray()` + `detectionP()` + `preprocessRaw()` + sample/probe QC + `bigmelon::es2gds()` (upstream) vs `process.metharray()` with QC args (this fork).

| Sample count | Upstream pipeline | This fork's `process.metharray()` | Speedup |
|---|---|---|---|
| 30  | 87.9 s  | 15.1 s | **5.8×** |
| 100 | 267.5 s | 24.8 s | **10.8×** |
| 200 | 537.3 s | 42.1 s | **12.8×** |

The speedup *grows* with cohort size because the upstream pipeline's dominant phase (`detectionP()`) scales linearly in the master process while this fork keeps it inside the parallel per-sample loop. Extrapolated to 1000 samples: ~45 min upstream → ~4 min with this fork.

## Installation

### Requirements

- **R 4.4 or later.** Download from <https://cran.r-project.org/> if you don't have it.
- **An R console.** Either the one that came with R, or [RStudio Desktop](https://posit.co/download/rstudio-desktop/) (free).
- **An internet connection** during install — R will download the package and its ~30 Bioconductor dependencies.
- **The `bigmelon` package** for GDS-file output (what `pipeline.preprocess()` / `process.metharray.exp()` / `process.metharray(layout = "gds")` all write). The install command below installs it for you.

### Install command

Copy and paste the entire block below into the R console:

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

# This fork (force = TRUE makes the install happen even if a same-or-newer
# upstream minfi is already on your library path).
BiocManager::install("sebhoss/minfi", force = TRUE)

# bigmelon for the GDS output of process.metharray.exp() and the
# downstream analysis (dasen, outlyx, prcomp, estimateCellCounts.gds).
BiocManager::install("bigmelon", force = TRUE)
```

The install takes **5–20 minutes** the first time because of all the Bioconductor dependencies. You'll see lots of text scroll by — that's normal.

R may interrupt with two questions; the answer to both is `n` (Enter):

- `Update all/some/none? [a/s/n]:` — type `n`. Updating other unrelated packages is a separate decision that has nothing to do with this install.
- `Do you want to install from sources the packages which need compilation? [y/n]:` — type `n`. The pre-built binaries are fine and don't need Rtools (Windows) / Xcode (macOS).

### Verifying you actually got the fork

This step matters. The feedback that triggered the work on this fork was that users tried `read.metharray(..., BPPARAM = ...)` and got *"unused argument (BPPARAM = ...)"* — meaning they were still on the upstream minfi, not this fork.

When you run `library(minfi)`, you should see this banner:

```
> library(minfi)
minfi 1.59.0.9000 -- sebhoss fork (https://github.com/sebhoss/minfi)
  process.metharray.exp(): samplesheet + base dir -> QC'd, LZ4_RA-
    compressed GDS in one fused pass.
  process.metharray(): lower-level fused reader, same per-sample
    pipeline; layout = 'gds' (default) or 'methylset' if you want
    a minfi MethylSet instead.
  read.metharray() / read.metharray.exp(): upstream API + new
    BPPARAM= argument for parallel IDAT reading.
  Upstream Bioconductor version (no fork-specific features):
  https://bioconductor.org/packages/minfi
```

If `library(minfi)` is silent, **you're on the upstream Bioconductor build, not this fork** — re-run the install line above with `force = TRUE`.

You can also confirm the version directly:

```r
packageVersion("minfi")
#> [1] '1.59.0.9000'
```

### If something goes wrong

- *"package 'X' is not available for this version of R"* — your R is too old. Reinstall R from <https://cran.r-project.org/> and try again.
- *A specific Bioconductor package fails to compile on Windows/macOS* — install [Rtools (Windows)](https://cran.r-project.org/bin/windows/Rtools/) or the Xcode command-line tools (on macOS, run `xcode-select --install` in a terminal), then re-run the install.
- *Anything else* — open an issue at <https://github.com/sebhoss/minfi/issues> with the error message you see.

## Usage

### A worked example you can copy

One file at the repo root, `pipeline.r`, is a runnable end-to-end methylation pipeline. It is split into two clearly-marked blocks:

- A **`CONFIG`** block declaring every per-study setting as an ordinary R variable (paths, sample sheet pattern, QC thresholds, cell-type panel, ...). Placeholders are filled in (`/path/to/idat-directory`, `my_study`, `batch1`, ...) so you can see the shape; replace them with your own values.
- A **`PIPELINE`** block that calls `pipeline.preprocess(arg = arg, ...)` for the pre-processing phase, then runs a downstream analysis on the resulting GDS: bigmelon's `outlyx` on raw betas, `dasen()` normalisation, PCA, and blood cell-type composition via `estimateCellCounts.gds`. The analysis section is the part you swap for a different study's needs.

To run on your own data, copy `pipeline.r` into a directory, edit the CONFIG block with your real paths and identifiers, then:

```sh
Rscript pipeline.r
```

To analyse multiple cohorts, copy `pipeline.r` to `pipeline-cohort1.r`, `pipeline-cohort2.r`, etc. and edit each copy's CONFIG block. (No environment-variable indirection — one file per cohort.)

The pipeline validates every required pre-processing input on startup and fails fast with a clear pointer at any broken value. It caches: re-running after a successful run reuses the existing GDS (re-analysing in seconds rather than minutes); flip `forceRebuild` / `forceRenorm` in the CONFIG block to overwrite.

To produce just the GDS without running any analysis (for use by a different analysis pipeline of your own), call `pipeline.preprocess()` directly from an R session:

```r
library(minfi)
res <- pipeline.preprocess(
    dataDirectory         = "/path/to/idat-directory",
    nonSpecificProbesPath = "/path/to/non-specific-probes.csv",
    targetPattern         = "batch1",
    datasetClass          = "my_study",
    annotationPackage     = "IlluminaHumanMethylation450kanno.ilmn12.hg19")
# res$gds_path / res$targets / res$keepSamples / res$keepProbes
```

The sections below cover the individual functions, in case you want to call them outside the pipeline.

### Experiment-level wrapper: `process.metharray.exp()`

This is the experiment-level wrapper that `pipeline.preprocess()` calls. Use it directly if you want to bypass `pipeline.preprocess`'s validation layer — for example, if your samplesheet is constructed programmatically rather than read from a file, or you want finer control over the `drop_probes` set. Takes a samplesheet (with a `Basename` column) + an optional `base` IDAT directory + the annotation package name, and produces a QC'd, LZ4_RA-compressed, bigmelon-compatible GDS file. Sex-chromosome probes are derived automatically from the annotation; cross-reactive probes (or any other "I never want to see these CpGs" list) are passed in via `drop_probes`.

```r
library(minfi)
library(BiocParallel)
library(bigmelon)

res <- process.metharray.exp(
    base                  = dataDirectory,
    targets               = sampleData,                       # data.frame with Basename
    gds_path              = "study.gds",
    annotation_package    = "IlluminaHumanMethylation450kanno.ilmn12.hg19",
    drop_probes           = xReactiveProbes$TargetID,         # sex probes added automatically
    sample_detP_threshold = 0.01,
    probe_detP_threshold  = 0.01,
    verbose               = 2L,
    BPPARAM               = MulticoreParam(workers = 4)
)

targets <- res$targets   # samplesheet filtered to the samples that survived QC
gds     <- openfn.gds("study.gds", readonly = FALSE)
# ... your downstream analysis here (outlyx, dasen, prcomp, estimateCellCounts.gds, ...)
```

The returned list has `gds_path`, `keepSamples`, `keepProbes`, and `targets` (the input samplesheet re-indexed by `keepSamples`).

**Normalise once, re-analyse many times.** The GDS file is a self-contained checkpoint. Any future R session can re-open it for analysis without re-reading the IDATs:

```r
gds   <- openfn.gds("study.gds", readonly = TRUE)
betas <- read.gdsn(index.gdsn(gds, "betas"))
# ... your analysis here ...
closefn.gds(gds)
```

On a 30-sample test cohort the initial GDS write takes ~29 seconds. Each subsequent re-analysis takes **~160 ms** — ~175× faster than re-running the read pass.

**Differences from `read.metharray.exp()`.** `process.metharray.exp()` does the full pre-processing pipeline (read + detection p-values + raw preprocess + QC + GDS write), where `read.metharray.exp()` only does the raw IDAT read. The arguments overlap mostly — same `base` / `targets` semantics — except `process.metharray.exp()` does NOT strip directories from `targets$Basename`, so the canonical `<slide>/<array>` layout in Illumina samplesheets works directly without flattening.

### Lower-level fused reader: `process.metharray()`

`process.metharray.exp()` is a thin wrapper over this. Call it directly when you want finer control — e.g. to use `layout = "methylset"` instead of writing to a GDS, to skip annotation-driven sex-probe derivation, or to pass pre-resolved basenames without a samplesheet.

```r
res <- process.metharray(
    basenames             = basenames,
    gds_path              = "study.gds",
    pData                 = sampleData,
    drop_probes           = c(sexProbes, xReactiveProbes$TargetID),
    sample_detP_threshold = 0.01,
    probe_detP_threshold  = 0.01,
    verbose               = 2L,
    BPPARAM               = MulticoreParam(workers = 4))
```

`layout = "methylset"` returns an in-memory minfi `MethylSet` instead of writing a GDS; use it if your downstream is minfi-only (`bumphunter`, `dmpFinder`, `getBeta`, ...) and you don't want a GDS at all. Detection p-values and QC masks are attached as `metadata(mSet)$detP` / `$keepSamples` / `$keepProbes`. The shipped `pipeline.r` always uses the GDS layout via `pipeline.preprocess()`.

**Common QC arguments** (all optional; leaving them `NULL` produces an unfiltered result equivalent to `preprocessRaw(read.metharray(...))`):

| Argument | What it does |
|---|---|
| `drop_probes` | Character vector of CpG names to skip during the read pass (sex-chromosome probes, cross-reactive probes, ...). |
| `sample_detP_threshold` | Drop any sample whose mean detection p-value is ≥ this threshold. The returned `keepSamples` reports which samples survived. |
| `probe_detP_threshold` | Drop any probe where at least one surviving sample has detection p-value ≥ this threshold. The returned `keepProbes` reports the mask. |

### Lowest level: parallel IDAT reader `read.metharray()`

For users who want only the raw `RGChannelSet` (i.e. you'll do your own `detectionP()` / `preprocessRaw()` / QC after), use the upstream API plus the new `BPPARAM` argument:

```r
library(minfi)
library(BiocParallel)

rgSet <- read.metharray(
    basenames = paste0(dataDirectory, "/", sampleData$Basename),
    verbose   = 2L,
    BPPARAM   = MulticoreParam(workers = 4)
)
```

**How many workers?** Use the number of physical CPU cores on your machine minus one. On an 8-core laptop, that's `workers = 7`. Asking for more workers than cores does not make things faster.

**Windows users:** `MulticoreParam` is not available on Windows. Use `SnowParam(workers = 4)` instead — same effect, different mechanism.

**Verbosity levels** (apply to every fork-modified function):

| `verbose` | What you see |
|---|---|
| `0L` (or `FALSE`) | Silent. |
| `1L` (or `TRUE`) | Phase summaries + per-sample "Reading ..." messages from each worker. |
| `2L` | All of the above plus master-side progress lines every chunk (`progress 200/1000 (20.0%) elapsed 12.3s, ETA 49.4s`) and extra context (array detected, output matrix dimensions, memory footprint). Recommended for long runs so you can see activity. |

## Migration from upstream minfi

If you already have a working script that uses upstream Bioconductor minfi, the changes you need to make are minimal.

### Adding parallel IDAT reading

```r
# Before
rgSet <- read.metharray(basenames, verbose = TRUE)

# After
rgSet <- read.metharray(
    basenames,
    verbose = 2L,                          # was TRUE; integer 0/1/2 now
    BPPARAM = MulticoreParam(workers = 4)  # new: parallel reading
)
```

Everything else in your script keeps working unchanged.

### Switching to the fused pipeline

If your script reads IDATs and then runs `detectionP()` + `preprocessRaw()` + QC filtering, you can collapse all of that into a single `process.metharray.exp()` call:

```r
# Before
rgSet <- read.metharray.exp(base = dataDirectory, targets = sampleData, verbose = TRUE)
detP  <- detectionP(rgSet)
mSet  <- preprocessRaw(rgSet)
rm(rgSet)
keepSamples <- colMeans(detP) < 0.01
mSet        <- mSet[, keepSamples]
detP        <- detP[, keepSamples]
detP        <- detP[match(featureNames(mSet), rownames(detP)), ]
keepProbes  <- rowSums(detP < 0.01) == ncol(mSet) &
    !(featureNames(mSet) %in% sexProbes) &
    !(featureNames(mSet) %in% xReactiveProbes$TargetID)
mSet        <- mSet[keepProbes, ]
gds <- es2gds(mSet, "study.gds")
rm(mSet); closefn.gds(gds)
gds <- openfn.gds("study.gds", readonly = FALSE)

# After
res <- process.metharray.exp(
    base                  = dataDirectory,
    targets               = sampleData,
    gds_path              = "study.gds",
    annotation_package    = "IlluminaHumanMethylation450kanno.ilmn12.hg19",
    drop_probes           = xReactiveProbes$TargetID,    # sex probes auto-added
    sample_detP_threshold = 0.01,
    probe_detP_threshold  = 0.01,
    verbose               = 2L,
    BPPARAM               = MulticoreParam(workers = 4)
)
targets <- res$targets
gds     <- openfn.gds("study.gds", readonly = FALSE)
```

The resulting GDS file has the same node layout `bigmelon::es2gds()` writes, so the rest of your downstream code (`outlyx`, `dasen`, `prcomp(gds, ...)`, ...) works without changes.

**Minfi-only downstream?** If you don't want a GDS at all (e.g. your downstream is `bumphunter` / `dmpFinder` / `getBeta` / `combineArrays`), call the lower-level `process.metharray()` with `layout = "methylset"` instead — it returns a `MethylSet` identical to `preprocessRaw(read.metharray(...))`, but built in one fused pass with detection p-values and QC masks attached as metadata. See the *Lower-level fused reader* section above for details.

### Mixed-cohort scripts (old `force = TRUE`)

If your upstream script used `force = TRUE` to handle IDATs with different probe counts (e.g. a mix of early-access and final-release EPIC samples):

```r
# Before
rgSet <- read.metharray(basenames, force = TRUE)

# After
rgSet <- read.metharray(basenames)
```

Just remove the `force` argument. This fork auto-detects mixed probe counts and produces output equivalent to the old `force = TRUE` behaviour (output is restricted to the intersection of probe addresses across all versions).

Mixing different *array types* entirely (e.g. 450k + EPIC) is still a hard error — use `combineArrays()` for that.
