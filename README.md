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
