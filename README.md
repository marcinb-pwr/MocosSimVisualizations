# MocosSimVisualizations

Create a visual report for a completed MocosSim trajectory from its
`output_daily.jld2` artifact. Outputs include an interactive HTML dashboard,
high-resolution PNG figures, SVG source figures, and dated CSV data.

## Run

Use Julia 1.7.0, matching the MocosSim environment. This project pins JLD2 to
the same 0.4.20 version used by MocosSim. Check the version before running:

```sh
julia --version
```

It must report `1.7.0`. If `julia` launches another version, set `JULIA` to
the Julia 1.7.0 binary and use it for every command below. For example, in the
environment where this project was tested:

```sh
JULIA=/Users/marcinbodych/Workspace/saxocov/julia-1.7.0/bin/julia
"$JULIA" --version
```

PNG export requires `rsvg-convert` from librsvg. On macOS with Homebrew, install
it with `brew install librsvg`; check it is available with
`rsvg-convert --version`.

Install the Julia dependency once:

```sh
"$JULIA" --project=. -e 'using Pkg; Pkg.instantiate()'
```

Pass either a run directory containing `output_daily.jld2` or the artifact
itself:

```sh
"$JULIA" --project=. scripts/visualize_run.jl /path/to/run/day_360_seed_.../
"$JULIA" --project=. scripts/visualize_run.jl /path/to/output_daily.jld2 --trajectory-id 1
```

By default, output files go into `RUN_DIR/visualizations` (or a `visualizations`
folder next to the supplied file):

- `trajectory_dashboard.html`: standalone interactive dashboard with hover
  date/value annotations, wheel and button zoom, drag-to-pan, reset, and
  clickable legends. It also links to the PNG figures.
- `trajectory_dashboard.svg` and `trajectory_dashboard.png`: the full
  dashboard in vector and raster formats.
- `daily_epidemic_outcomes.png`: daily infections, detections, deaths, and
  hospitalizations as trailing 7-day averages.
- `age_group_detections.png` and `age_group_deaths.png`: age-specific daily
  outcomes as trailing 7-day averages.
- `contact_setting_infections.png`: daily infections attributed to each
  contact setting as trailing 7-day averages.
- `cumulative_outcomes.png`: cumulative infections, detections, deaths, and
  hospitalizations.
- Matching `.svg` files are written for each figure.
- `daily_trajectory.csv`: daily values with both `simulation_day` and
  calendar `date` columns, plus `gt_` columns for available ground-truth values.
- `trajectory_summary.csv`: cumulative totals, date range, and the household
  attribution readout.

Use `--output-dir DIR` to choose another destination. The script reads the
already-generated daily output and does not need the run's checkpoint files.
Ground truth is loaded automatically from this project's `gt/` directory;
pass `--gt-dir DIR` to use a different copy.

## Dates and chart definitions

Calendar dates assume simulation day 1 is **2020-09-02**. This date is applied
to dashboard axes, hover annotations, figure axes, and both CSV exports. The
assumption is written into the dashboard and summary. Daily total outcomes in
the dashboard are unsmoothed; the age and contact-setting panels use trailing
7-day averages. The separate daily-outcome PNG uses trailing 7-day averages as
well. The average uses the available days at the beginning of the series, so
it starts with a one-day value and reaches a full seven-day window on day 7.

## Ground-truth overlays

The dashboard always loads GT detections, deaths, hospitalizations, and
age-specific detections and deaths from `gt/`. Solid lines show the simulated
trajectory; dashed lines show GT, using the same color for each corresponding
metric or age band. GT data is aligned by its `day` column to the simulation
day, with day 1 dated **2020-09-02**. Plots show the shared horizon when a GT
series is shorter than the simulation. GT values are also included in
`daily_trajectory.csv` under `gt_`-prefixed columns.

The bundled GT files do not provide a matching total-infections or
contact-setting series, so those simulation plots have no GT overlay.
The `gt/` directory also retains its school-specific source files; these are
not overlaid on contact-setting infections because those measures are not
directly equivalent.

## Optimizer report figures

When the input run directory (or its parent) contains optimizer report files,
the HTML dashboard adds a **Run analysis reports** section. It previews
`*_fitness_by_horizon.png`, `*_score_evolution.png`, and
`*_best_<horizons>_vs_gt.png` files, with links to matching SVGs and CSVs when
available. Keep the report files beside the run directory so the dashboard's
relative links work. Reports are discovered when the dashboard is generated;
regenerate it after an active run produces its reports to include new files.

## Refresh a live optimizer run report

Use the standalone Julia 1.7.0 script to build or refresh a report from saved
candidate outputs. It does not launch simulations or modify the run directory.
For a run in the sibling `MocosSimTemporalAdjustment` repository:

```sh
RUNS=../MocosSimTemporalAdjustment
"$JULIA" --project=. scripts/refresh_run_report.jl \
  --run-dir "$RUNS/runs/dec14" \
  --profile "$RUNS/experiments/dec14.toml" \
  --gt-dir "$RUNS/gt" \
  --output-dir partial-results/dec14 \
  --title "Dec 14 run" \
  --no-png
```

Change the profile path if the setup uses a differently named TOML file. Rerun
the same command as the SLURM run saves more candidates. The script summarizes
completed `day_<horizon>_seed_*` directories, selects each horizon's best
candidate by profile score plus temporal penalty, and shows unfinished stages
as in progress. It supports both `day_<horizon>_seed_*` output directories and
SLURM runs under `fit/slurm_day_<horizon>_round_*/candidate_*`. For SLURM
candidate groups with multiple replicates, it ranks by the median score of
completed replicates and displays the replicate closest to that median. A best
completed output from a stage without a checkpoint is marked provisional.
`daily_age_total_detections.csv` and
`daily_age_total_deaths.csv` are preferred for aggregate GT overlays when
present. Each per-trajectory dashboard includes daily detection/death curves
by strain and a cumulative detections/deaths breakdown. Its
`trajectory_summary.csv` records those totals for that trajectory. The report
landing page links to the dashboards rather than duplicating the breakdown in
a table. `inputs/<fit>_strain_statistics.csv` remains available for selected
representatives across horizons. Dark figure comes from each saved
`evaluation.json`; SLURM candidate groups show median overall and recent ratios
across completed replicates, with the 2.5–4.0 target status applied to the
overall ratio. The report also summarizes median overall and recent ratios from
saved `screen/day_<horizon>/**/evaluation.json` files; its companion CSV retains
one row per screening evaluation.

Household attack rates are read from each candidate's saved
`household_attack_rate.json`, including household and care-unit rates. The
report plots per-horizon medians across candidate outputs and links a
candidate-level CSV with rates, counts, and source paths. If a candidate has
multiple trajectories, its median is computed first so each candidate output
contributes once to the horizon median. Saved screening/grid JSON metrics
remain available separately. The model's measure uses single-introduction
household outbreaks with 14-day follow-up; the report does not infer this rate
from daily household attribution.

Unchanged trajectory dashboards are reused on later refreshes; changed best
candidates and new horizons are rendered. The summary table, overview figures,
and HTML index are updated each time. Pass `--force` to regenerate all
dashboards. Output includes `index.html`, `partial_candidate_summary.csv`,
overview SVG figures and an interactive dashboard per horizon with a
usable completed output. The report output directory must be outside the
source run directory. Add `--no-png` to skip PNG rendering and use SVG images
in the HTML report; this mode does not require `rsvg-convert`. Without that
option, PNG export requires `rsvg-convert`.

## Grid dark-figure report

Create a comparison and daily timeline from a grid-warmup result:

```sh
"$JULIA" --project=. scripts/visualize_grid_dark_figure.jl \
  /path/to/grid_result.json
```

You can pass the grid run directory instead of the JSON file, or set
`--output-dir DIR`. By default, outputs go to
`GRID_RUN_DIR/dark_figure_visualization/`:

- `dark_figure_report.html`: parameter scatter plus an interactive timeline.
- `dark_figure_by_parameters.svg` and `.png`: dark figure versus
  `mild_detection_prob`, colored by `age_coupling_param`, with the 2–4
  warmup band. Hover points for attack rate, detections, deaths, and band
  status.
- `dark_figure_timeline.svg` and `.png`: the default selected candidate's
  trailing-seven-day ratio.
- `dark_figure_candidates.csv`: one row per complete evaluation.
- `dark_figure_timeline.csv`: daily episode and detection counts, plus
  cumulative and trailing-seven-day ratio-of-sums for every complete
  evaluation.

The timeline can switch between cumulative and trailing-seven-day windows.
Day `d` covers `[d−1,d)`. A ratio is blank wherever its window has zero
detections; infection and detection dates are separate, so short-window
ratios reflect timing as well as ascertainment. Daily infection episodes are
read from `grid_metrics.json` when present, otherwise from the matching
`output_daily.jld2`; their sum must match the forest-derived infection total
in `grid_metrics.json`. Both infection episodes and reinfections are included.

Ground truth supplies observed detections and deaths but no independent
total-infection estimate, so the report does not plot a GT dark figure.

## Age groups and household attribution

Age-specific detections and deaths use the age bands present in the simulator's
daily output, matching the RKI groupings used by the model: ages `0–4`,
`5–14`, `15–34`, `35–59`, `60–79`, and `80+`. All displayed labels are in
English.

The household count comes from `daily_householdcontact`. It counts infection
events that the simulation's transmission tree attributes to household
contact. It is an approximate, potentially biased attribution, not a count of
unique infected households, a household secondary attack rate, or proof of
causality. The dashboard and summary CSV label it accordingly.

## Tests

```sh
"$JULIA" --project=. test/runtests.jl
```

### Daily reports with reinfections

Standalone dashboards and partial fit reports both prefer the GT files
`daily_age_total_detections.csv` and `daily_age_total_deaths.csv` when present.
The files `daily_detections.csv` and `daily_deaths.csv` remain fallbacks.

For episode-based launcher output, the embedded variant series are authoritative.
An older `strain_daily.jld2` beside the file cannot replace them. The reader
checks daily variant sums against the trajectory totals. The CSV includes
`daily_first_infections` and `daily_reinfections`. Both are counts of episodes.
Their daily sum is `daily_infections`. The trajectory summary reports both
totals so the number of people ever infected stays separate from the
number of subsequent infection episodes. Separate legacy sidecars are still
supported for older trajectories. Regenerate reports in a fresh directory
after re-running a simulation. The old aggregates alone cannot restore lost
detections.

### Transmission report

Use Julia 1.7.0 and run `julia --project=. scripts/transmission_report.jl report.html timing_*.json`
with MocosSimLauncher transmission reports from one scenario, one file per
seed with the same observation limit. Open the self-contained HTML offline.
The Polish dashboard compares within-household and other contacts by source
household size. Histogram bins are one day wide. The grouped ECDF reports
fractions below integer day boundaries. Pooled means use counts and sums.
Min–max ranges summarize seed means with observations. Published SI confidence
intervals provide context only. Avoid pooling different configurations.
