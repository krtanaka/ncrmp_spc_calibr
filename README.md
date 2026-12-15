# Updating SPC calibration

This workflow fits the original Calibr GLM and GLMM models using the supplied
new SPC summaries and existing belt and tow data. It then prepares calibrated
abundance and biomass datasets for species in MHI, SAMOA, MARIAN, NWHI and
PRIAs. Run the commands from the project root.

## What goes into Calibr

Put the supplied `site_summary_SPECIES_I.parquet` in `data/tanaka_2026`.
The existing files `data/belt.site.<metric>.size.20002009.<region>.rds` and
`data/tow.segment.<metric>.size.20002017.<region>.rds` are also required.

The supplied SPC file is **already a site-level summary**. Its supplier
describes excluding training/excluded dives and cryptic/non-fish records,
combining some species codes, averaging diver cylinders/replicates, and
applying a biomass length conversion. This repository does not recreate
those upstream steps from raw observations.

For each region, `read_nspc_summary()` checks the supplied fields and repairs
the known 2026 dates encoded as year `0026`. Then `spc_calibr()` creates:

| Calibr field | SPC source |
| --- | --- |
| `BLOCK` | island, depth bin and reef zone |
| `REP` | identifier assigned from coordinates and date |
| `GROUP` | `FISH_GROUP` |
| `METHOD` | `METHOD` (nSPC) |
| `DENSITY` | `DENSITY_M2` for abundance; `BIOMASS_G_M2` for biomass |
| `PRESENCE` | `PRESENT` |

SPC is combined separately with prepared belt and tow observations. Calibr
receives exactly those six columns. I-only SPC is the calibration reference.
The supplied IUN summary is intended for standard time-series comparisons;
IUNFT is not used for calibration. The old `0_prep_nspc_data.R` and
`0_compare_nspc_data.R` scripts are not part of this revision.

## 1. Set up R

Use R 4.6.0 and Git. The project uses `renv.lock` and a project-local R
library; it does not require changing a shared Calibr installation. From
PowerShell at the project root:

```powershell
Rscript -e "renv::restore(exclude = 'Calibr', prompt = FALSE)"
$src = Join-Path $env:TEMP ("Calibr-" + [guid]::NewGuid())
git clone https://github.com/marcnadon/Calibr.git $src
git -C $src checkout c01a645d1f2b1cd142c079008a71ad9f00d82c56
git -C $src apply (Join-Path $PWD "script\calibr_glmm_group_names.patch")
$lib = Rscript -e "cat(renv::paths`$library())"
R CMD INSTALL --library="$lib" "$src"
```

Check each command succeeds before continuing. Source installation may
require the R build tools appropriate to your platform. The patch corrects
group-name matching in that exact Calibr revision; restoring the unpatched
package alone is not sufficient. Restore may install the unpatched package
even with the exclusion, so always complete the patch-and-install commands.
Reapply the patch after restoring/reinstalling
Calibr. The project library is activated on starting R in the project
directory. A TMB/glmmTMB version mismatch must be resolved before interpreting
GLMM results.
`renv::status()` may report Calibr as out of sync because the patched package
was installed from local source; do not restore the unpatched version without
reapplying the patch.

## 2. Inspect prepared inputs (optional)

For example:

```powershell
Rscript script\0_inspect_calibr_inputs.R abund NWHI
Rscript script\0_inspect_calibr_inputs.R biom NWHI
```

This prints the first rows and group counts for the SPC/belt and SPC/tow
inputs. It does not fit models or change outputs.

## 3. Run Calibr

```powershell
$env:CALIBR_WORKERS = "2"
Rscript script\1_run_calibr.R
```

This fits both original GLM and GLMM for each metric, region and survey.
Matching exports under `output/spc_<belt|tow>_<metric>_<region>_<model>` are
replaced. The worker limit applies to Calibr's parallel model fits; increase
it cautiously. Each job has a fixed seed and writes `run_provenance.rds` beside
its exports with settings, input/script hashes, package versions and warnings.
Repeatability assumes the same inputs and locked environment; numerical
results need not be bit-identical across platforms or numerical libraries.

The original preparation divides belt and tow calibration densities and
presence indicators by transect or segment counts; dataset preparation uses
the existing observation-level calculation. Check the intended units and
effort normalization before interpreting results.

For a narrow refresh, supply a group, followed optionally by metric, region,
model and method. Group-only refreshes require existing exports and update
their matching rows:

```powershell
Rscript script\1_run_calibr.R APVI abund MARIAN GLMM tow
```

To write elsewhere, set `CALIBR_OUTPUT_DIR` to an existing directory before
running either step 3 or 4. For example, `$env:CALIBR_OUTPUT_DIR = "output"`.

## 4. Prepare calibrated datasets

```powershell
Rscript script\3_prepare_calibrated_data.R
```

Both metrics and all regions run by default. Change `workers` near the top
of the script if needed. Matching files
`output/calibr_df/calibr_<species>_<metric>_<region>.RData` are replaced.
Each contains `df`, compatible with the plotting script, and
`calibration_factors`. Per-region/metric `data_preparation_*.csv` reports
record saved and skipped species, factor sources and reasons.

Factors come from each survey's own GLMM summary, using either the survey
row or its matching SPC row. Consistent global fallback factors are retained.
Missing, conflicting, non-finite or non-positive positive-density factors are
not invented: affected species are skipped. Calibr rounds exported factors,
so a small positive factor can appear as zero. Older files for skipped species
are **not removed**; `stale_output` flags them in the report and the script
warns about them. Check the report before using existing files.

## 5. Optional plots

`script/3_plots.R` loads an existing calibrated dataset; choose the metric,
region and species near its top. `script/2_coefficients.R` makes GLM
coefficient plots. Neither is required to produce calibrated datasets.
