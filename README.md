# simpleclustsim

This repository contains research code and processed simulation
summaries for the simulation study in the paper
["Adaptively-Structured Mixed Models for Simple Clustered Data"](https://arxiv.org/abs/2401.11827).

This version accompanies the revised paper. The HGAM comparator in the
main simulation studies is the cubic factor-smooth model fitted with
`bam(discrete = TRUE)` (`HGAM-GS-FS-CR-K10` in the code; HGAM in the figures).
The original comparator, `HGAM-GS`, is retained for the historical preliminary
comparisons only.

## Contents

- `R/`: helper functions used to construct, run and analyse the simulation
  studies.
- `instances/2re/`: simulation code and processed results for the two
  random-effect simulation setting.
- `instances/3re/`: simulation code and processed results for the three
  random-effect simulation setting.
- `instances/sitar/`: simulation code and processed results for the growth-curve
  simulation setting.
- `scripts/reproduce_paper_figures.R`: script to regenerate the paper figure
  panels from the saved processed summaries.

The full raw checkpoint outputs from the simulation runs are not included. These
files are large and machine-specific. Instead, the repository includes the saved
summary files used to produce the figures in the paper, especially files in

```text
instances/<case>/analysis/output/
```

including `paper_plot_data.csv` and `oracle_reference_data.csv`.

## Reproducing the paper figure panels

Install the required packages from the repository root. The two supporting
research packages are pinned to the public revisions accompanying this paper:

```r
install.packages(c("remotes", "devtools", "tidyverse", "here", "tikzDevice"),
                 repos = "https://cloud.r-project.org")
Sys.setenv(R_REMOTES_UPGRADE = "never")
remotes::install_github("heogden/adastrumm@b4a243f0c1b33ba5688a43f177b366bb96726499")
remotes::install_github("heogden/simpleclust@e80ef92f76d5b06f31d46af94ed330712897bbaf")
remotes::install_deps(dependencies = NA)
```

The pinned revisions correspond to `adastrumm` 0.2.0 (`paper-v1`) and
`simpleclust` 0.1.1 (`v0.1.1`). The local revision smoke test and figure
regeneration were run under R 4.6.1 on Linux with `mgcv` 1.9-4 and
`tikzDevice` 0.12.6; the smoke test used the revised `simpleclust` fitting
code before the documentation-only version increment. These are compatibility
checks, not a record of all package versions on the original HPC system.
The complete historical environment is not locked by these instructions.
A LaTeX installation compatible with `tikzDevice` is needed for figure regeneration.

The optional `knapsack` package is used only for packing jobs into HPC
processes. It is not required for regenerating figures or summaries, the
local fitting test, or rerunning individual manifest rows. Do not use
`dependencies = TRUE` for the installation above unless you also intend
to install the optional scheduling dependency.

Then from the repository root run

```bash
Rscript scripts/reproduce_paper_figures.R
```

This regenerates the TikZ figure files from the saved CSV summaries.

## Reproducing the additional preliminary comparisons

The original method comparison is retained in `instances/pilot_run_analysis/`.
The additional HGAM comparisons use the same five preliminary settings and
two seeds per simulation case. To regenerate the combined 16-specification
comparison from the saved per-case CSVs, run

```bash
Rscript scripts/mgcv_preliminary_full.R combine
```

The outputs are `instances/pilot_mgcv_preliminary/output/hgam_all_16_by_cell.csv`
and `hgam_all_16_summary.csv`. The original preliminary HGAM result is reused
rather than fitted twice. Ten cells are incomplete in the archived comparison,
all for the two non-discretized factor-by specifications with separate smoothing
parameters. Their combined error summaries are reported as missing. The
selected cubic factor-smooth specification has complete preliminary results. The additional fits were generated in stages by
`scripts/mgcv_review_pilot.R`, `scripts/mgcv_k10_pilot.R` and
`scripts/mgcv_preliminary_full.R`, using their `prepare` and `analyse` stages.
See the comments at the start of each script for the commands. The
`cr10_discrete_check/` subdirectory contains processed comparisons of the
paired discrete and non-discrete fits; `scripts/check_hgam_cr10_discrete.R`
regenerates these comparisons if the raw pilot results are available. The
other `check_mgcv_*_specs.R` scripts test the wrapper interfaces on small
simulated datasets.

The FVE sensitivity study has 120 runs (four thresholds on the same 30
datasets). To regenerate the numerical summary from the archived scalar
metrics, run

```bash
Rscript scripts/summarise_adastrumm_fve.R
```

This uses base R only and writes `adastrumm_fve_summary.csv` alongside
`adastrumm_fve_run_metrics.csv` in `instances/pilot_adastrumm_fve/output/`.
The relative errors are computed at each simulation cell after aggregating
across its two seeds, then combined using a geometric mean. To repeat the
fits, use `scripts/prepare_adastrumm_fve.R` and submit the generated jobs in
all three `instances/<case>/pilot_adastrumm_fve/main_run/` directories. After
collecting the raw results, run `Rscript scripts/collect_adastrumm_fve.R`.
This writes a separate `_rerun.csv` file; it does not replace the archived
paper metrics. To summarise that rerun, supply its input and a new output
path to `scripts/summarise_adastrumm_fve.R` as two arguments.

## Simulation scripts

The scripts in `instances/<case>/full/` record the workflow used to run the full
simulation studies. They were written for the computing environment used for the
paper and may need adaptation before being run on another machine or HPC system.

The growth-curve simulations were run in two stages. The main general-purpose
methods were run first. The fitted SITAR comparator was added later using
`instances/sitar/full/simstudy_sitar_method.R`, and incorporated into the
processed summaries. This reflects the workflow used for the paper. The saved
summary files in `instances/sitar/analysis/output/` are the results used to
produce the published figures.

### Revised full-study results and historical workflow

The full simulation studies were revised by running the selected cubic
HGAM specification, retaining the fits of the other methods. The original
`setup_full.csv`, `full_run_cells.csv` and process-level scheduling files
record the earlier runs, not the final set of simulations used in the
revised paper. For the final set, use these files under each
`instances/<case>/full/output/` directory:

- `selected_full_run_manifest.csv`: one row per intended run, with case,
  subcase, method, seed and unique `run_id` (process IDs are historical
  scheduling metadata and need not be unique across stages).
- `selected_full_run_cells.csv`: the final included method/setting cells.
- `full_status_summary.csv` and `full_run_final_counts.csv`: final run counts
  and fitting status, including five isolated HGAM timeouts in the SITAR case.

The selected HGAM was assessed in the feasibility trial using
`scripts/run_selected_hgam.R`; the trial decisions and full-study HGAM setup
are in `instances/<case>/feasibility/selected_hgam/output/`. The final
analysis contains 48,300 intended runs across the three cases, of which
48,295 produced checkpoints. The two largest SITAR cells were excluded for
HGAM on feasibility grounds, rather than counted as failed full-study runs.

`scripts/incorporate_selected_hgam.R` records the staged replacement and
analysis workflow actually used. It needs the original pre-replacement raw
checkpoints, scalar status RDS files and the new HGAM checkpoints; it is
not intended to run on this summaries-only archive. Likewise, the original
full-study/feasibility scripts and the SITAR incorporation script document
historical HPC workflows and require their corresponding raw results.
Some of the shared processed summaries have since been replaced with the
revised results. Do not run these historical stages over the archived
summaries to reproduce the paper figures. Use the figure regeneration script
instead.

For a small local test of the revised fitting code, run

```bash
Rscript scripts/check_revision_smoke.R
```

To rerun a specific full-study job without Iridis, choose its row number
from the revised manifest and supply a new output path, for example:

```bash
Rscript scripts/run_manifest_row.R 2re 1 /tmp/2re-run-1.rds
```

This runs one simulation and saves its result without overwriting the
archived outputs. The manifest gives the exact cases, methods, settings and
seeds for rerunning the full study; for bulk computation, adapt the
checkpointed HPC helpers to the local computing environment. The included
HPC preparation scripts generate SLURM scripts for Iridis and are not
portable job submission instructions for all clusters.

### Optional HPC scheduling dependency

The historical job-packing workflow uses `knapsack` 0.3.2, R-Forge Optimist
revision 416. This package is not on CRAN. The original source archive is
listed on the [R-Forge project page](https://r-forge.r-project.org/R/?group_id=1034):

```r
install.packages("https://download.r-forge.r-project.org/src/contrib/knapsack_0.3.2.tar.gz",
                 repos = NULL, type = "source")
```

The download host could not be resolved during the final release preparation,
so availability of this archive is not guaranteed. The project's
[read-only GitHub mirror](https://github.com/r-forge/optimist) also retains
its source history; use the matching historical revision if installing from
that history. Installation from the mirror has not been verified here.
A Fortran compiler is required for a source build. The Fortran routines are
subject to their original licence restrictions. Alternatively, use the final
manifests with your own job scheduler or rerun individual rows locally;
job packing changes the allocation of jobs to processes, not their model
specifications or seeds.

## Additional simulation summaries

The processed CSV summaries used to make the paper figures are included in
`instances/<case>/analysis/output/`.

The preliminary method comparison described in the Supplement was run using
`instances/<case>/pilot_methods/simstudy.R`. Processed per-case results are
included as `instances/<case>/pilot_methods/relative_metric_tab_<case>.csv`.
The combined CSV summaries used to make the global method choices are included
in `instances/pilot_run_analysis/output/`.

Processed summaries from the computational feasibility trial are included in
`instances/<case>/feasibility/output/` and
`instances/feasibility_analysis/output/`. Final run-matrix and run-status CSV
files for the full simulation studies are included in
`instances/<case>/full/output/`.

Raw checkpoint outputs, cluster log files, generated SLURM scripts,
`.Rda`/`.rds` files and machine-specific storage directories are not included.
The per-case original feasibility summaries and original cutoff comparison
record the earlier study; the combined feasibility decisions and selected
HGAM trial summaries describe the revision.
