# Repository guidance

- Use Julia 1.7.0 for development and validation. Keep the Julia and JLD2
  compatibility pins in `Project.toml` and `Manifest.toml` unless an upgrade is
  explicitly requested.
- Run the test suite with the Julia 1.7.0 executable:
  `julia --project=. test/runtests.jl`.
- PNG exports require `rsvg-convert` from librsvg. When changing chart output,
  validate both the SVG source and a rendered PNG.
- The bundled `gt/` directory is the default ground-truth source. Preserve its
  files and align its `day` values with the fixed simulation start date,
  2020-09-02. Keep available GT overlays visible by default and distinguish
  them from simulation data.
- Do not commit generated run outputs or overwrite source trajectory artifacts.
  Keep changes scoped to this project and its bundled reference data.
