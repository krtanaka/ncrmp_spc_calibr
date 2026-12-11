# SPC calibration

NCRMP survey-data calibration using the R Calibr package.

## Updated nSPC summaries

Place the supplied Parquet files in `data/tanaka_2026/`. The workflow uses:

- `site_summary_SPECIES_I.parquet` as the nSPC calibration reference. This
  contains instantaneous observations only.
- `site_summary_SPECIES_IUN.parquet` for standard NCRMP time-series summaries.
  IUNFT is intentionally excluded from calibration because F/T observations
  represent additional effort and are not directly comparable.

The summaries already apply the site-level species grouping, species-code
combination, cryptic/non-fish exclusions, replicate averaging, and biomass
length-conversion factor. The workflow uses `DENSITY_M2` and `BIOMASS_G_M2`;
it does not rebuild these site values from observation-level records.
For 2026 rows, the supplied `DATE_` timestamp carries year `0026`; the reader
repairs that year from the matching `OBS_YEAR` value before calibration and
plotting.

Install the R `arrow` package to read the Parquet summaries:

```r
install.packages("arrow")
```

If Calibr is not installed, install the upstream package with
`remotes::install_github("marcnadon/Calibr")`.

The installed Calibr revision `c01a645d1f2b1cd142c079008a71ad9f00d82c56`
has a GLMM group-name bug: it incorrectly labels group-specific estimates as
global. Run the following PowerShell commands from the project root to apply
the included fix and install this revision into a separate R library without
changing a shared installation:

```powershell
$src = Join-Path $env:TEMP ("Calibr-" + [guid]::NewGuid())
$env:R_LIBS_USER = Join-Path $env:USERPROFILE "R-calibr-fixed"
New-Item -ItemType Directory -Force $env:R_LIBS_USER | Out-Null
git clone https://github.com/marcnadon/Calibr.git $src
git -C $src checkout c01a645d1f2b1cd142c079008a71ad9f00d82c56
git -C $src apply (Join-Path $PWD "script\calibr_glmm_group_names.patch")
R.exe CMD INSTALL --library=$env:R_LIBS_USER $src
```

GLMM also requires a TMB version compatible with the installed `glmmTMB`;
resolve any package version-mismatch warning before running. On Windows,
`1_run_calibr.R` adds the separate `R-calibr-fixed` library above to
`.libPaths()` when that directory exists. Install compatible Windows binaries
of `TMB` and `glmmTMB` into that library together:

```r
calibr_library <- file.path(Sys.getenv("USERPROFILE"), "R-calibr-fixed")
dir.create(calibr_library, showWarnings = FALSE, recursive = TRUE)
install.packages(c("TMB", "glmmTMB"), lib = calibr_library,
                 repos = "https://cloud.r-project.org", type = "win.binary")
```

Restart R before running the calibration script if either package was already
loaded. To use the library interactively, run
`.libPaths(c(file.path(Sys.getenv("USERPROFILE"), "R-calibr-fixed"), .libPaths()))`
before loading either package. The patched Calibr library must be on
`.libPaths()` for every calibration invocation.
Existing GLMM exports created with the affected revision should be rerun.

Run scripts from the repository root in this order:

```powershell
Rscript script/0_compare_nspc_data.R
Rscript script/1_run_calibr.R
Rscript script/2_coefficients.R
```

Then open `script/3_plots.R` in RStudio, choose the measurement, region and
species near the top, and run the setup and data preparation sections before
running the plots you need. The script has instructions for each section.

`1_run_calibr.R` uses I-only nSPC data for calibration and runs both GLM and
GLMM for abundance and biomass across the five regions and belt/tow methods.
Pass a species code to refresh only that group while retaining
other groups in the calibration exports. Optional metric, region, model, and
method arguments can narrow the run further.
Set the `CALIBR_OUTPUT_DIR` environment variable to an existing directory to
write calibration exports somewhere other than `output`. Species-only runs
require existing exports in the selected directory.
The current all-group run also provides `output/calibration_status.csv`:
`group_specific` means a finite group-specific coefficient was exported,
`global_fallback` means the GLMM used its global coefficient,
`no_secondary_summary` means no secondary-method result was exported, and
`invalid_coefficient` identifies a missing, non-finite or non-positive
positive-density coefficient. Calibr rounds GLMM coefficients to two decimal
places, so a small positive coefficient can appear as zero in the export and
must not be used as a divisor.
`2_coefficients.R` summarizes the GLM results and accepts optional species
codes from its default list to limit which coefficient plots are refreshed.
Pass `all` to process every group in the available GLM summaries; groups
without finite presence and positive-only coefficients are skipped with a
message. Existing coefficient plots for processed groups are overwritten.
For step-by-step use in RStudio, open `script/2_coefficients.R` from the
repository-root project and run its numbered sections in order (Ctrl+Enter
on a selection, or use the section menu). In section 1, set
`species_selection <- "all"` (or a vector of codes from the default list)
and `workers <- 2L`. Leave `species_selection <- NULL` for the default list;
use `workers <- 1L` for sequential execution.
Section 4 starts the run. The Console shows a progress bar and saved/skipped
species counts after each batch of up to `workers` species finishes.
Inspect `plot_results` in the Environment pane for each species' status and
output path. This uses base R socket workers, including on Windows, with no
additional packages. Workers are stopped on completion or error.
In RStudio, run `script/3_prepare_calibrated_data.R` to generate calibrated
datasets for all species and five regions. Choose abundance or biomass with
`var`; run it again with the other setting if both are needed. Files are named
`output/calibr_df/calibr_<species>_<var>_<region>.RData` and matching files
are replaced. Set `workers <- 1L` for sequential processing. Each parallel
worker reads input data separately, so increase the worker count cautiously.
Progress appears in the Console; `batch_results` lists saved and skipped groups,
reasons for skips, and warnings. Groups without finite belt and tow GLMM
presence factors and positive density factors are skipped, including those
whose rounded density factor is zero. Valid global GLMM fallback factors are
used. Other errors stop the run and workers are closed.

Then open `script/3_plots.R`, choose one `var`, `region`, and `species`,
and run the script or desired sections. It loads the matching dataset; it
does not regenerate it. The datasets use the I-only reference to match the
calibration coefficients. Reusable functions are in `script/functions.R`.

```powershell
Rscript script/1_run_calibr.R APVI
Rscript script/2_coefficients.R APVI
Rscript script/2_coefficients.R all
Rscript script/1_run_calibr.R APVI abund MARIAN GLMM tow
```

Plots are saved under `output/plot`. To create map B, run the regional
overview and map C sections in order; the other map sections can be run
independently after setup and data preparation.

Maps use the R `sf` package and the bundled Natural Earth 1:10m land polygons
([Natural Earth](https://www.naturalearthdata.com/), public domain). They
use simple coastlines rather than satellite imagery and do not download tiles.
Existing maps made with EOx imagery retain the license terms shown on them.

The survey map (`map_a`) shows individual positive observations at their
original coordinates, colored by method. Islands without positive observations
have no points. The composite map (`map_b`) combines a regional overview with
the island map (`map_c`). The overview averages positive observations in
0.1-degree cells; the island map averages all observations at each location,
including zeros, which are shown as white points. Island panels have
independent axes and do not include close-ups. The method-and-year map
(`map_d`) shows positive observations averaged in 0.1-degree cells. Positive
values in the maps are capped at the 99th percentile for display.

The comparison script uses IUN for the standard time series.

`0_prep_nspc_data.R` is the older raw-data preparation workflow. Its generated
values are marked provisional because historical normalization remains
unresolved; do not use those outputs as a substitute for the supplied
site-summary files.
