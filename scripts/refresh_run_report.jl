module RunReport

using Dates
using JSON
using JLD2
using Printf
using Statistics
using TOML

module TrajectoryVisualization
include(joinpath(@__DIR__, "visualize_run.jl"))
end

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
const SUMMARY_COLUMNS = [
    "horizon", "completed_candidates", "best_objective", "data_score",
    "temporal_penalty", "selected_run", "stage_status",
]
const DASHBOARD_BASE_FILES = [
    "trajectory_dashboard.html",
    "trajectory_dashboard.svg",
    "daily_trajectory.csv",
    "trajectory_summary.csv",
]
const DASHBOARD_PNG_FILES = [
    "trajectory_dashboard.png",
    "daily_epidemic_outcomes.png",
    "age_group_detections.png",
    "age_group_deaths.png",
    "contact_setting_infections.png",
    "cumulative_outcomes.png",
]

dashboard_files(include_png) = include_png ?
    vcat(DASHBOARD_BASE_FILES, DASHBOARD_PNG_FILES) : DASHBOARD_BASE_FILES

function usage()
    println("""
    Refresh a report from saved MocosSim candidate outputs (no simulation replay):

      julia --project=. scripts/refresh_run_report.jl \\
        --run-dir PATH --profile PATH --gt-dir PATH [--output-dir PATH] [--title TEXT] [--force] [--no-png]

    --run-dir must contain day_<horizon>_seed_* candidate directories.
    --profile is the TemporalAdjustment TOML profile used to score candidates.
    --gt-dir accepts scorer GT files; daily_age_total detections/deaths are
    preferred over daily_detections.csv and daily_deaths.csv when present.
    """)
end

function parse_report_arguments(args)
    options = Dict{String,Any}("force" => false, "include-png" => true)
    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--force"
            options["force"] = true
            i += 1
            continue
        elseif arg == "--no-png"
            options["include-png"] = false
            i += 1
            continue
        end
        startswith(arg, "--") || (usage(); error("Unexpected argument: $arg"))
        pair = split(arg[3:end], "="; limit=2)
        name = pair[1]
        if length(pair) == 2
            value = pair[2]
        else
            i += 1
            i <= length(args) || (usage(); error("Missing value for --$name"))
            value = args[i]
        end
        if name in ("run-dir", "profile", "gt-dir", "output-dir")
            options[name] = abspath(value)
        elseif name == "title"
            options[name] = value
        else
            usage()
            error("Unknown option: --$name")
        end
        i += 1
    end

    haskey(options, "run-dir") || (usage(); error("--run-dir is required"))
    haskey(options, "profile") || (usage(); error("--profile is required"))
    options["gt-dir"] = get(options, "gt-dir", joinpath(REPO_ROOT, "gt"))
    options["output-dir"] = get(
        options, "output-dir",
        joinpath(REPO_ROOT, "partial-results", basename(normpath(options["run-dir"])),
    ))
    options["title"] = get(options, "title", basename(normpath(options["run-dir"])))

    isdir(options["run-dir"]) || error("Run directory not found: $(options["run-dir"])")
    isfile(options["profile"]) || error("Profile not found: $(options["profile"])")
    isdir(options["gt-dir"]) || error("Ground-truth directory not found: $(options["gt-dir"])")
    options["output-dir"] == options["run-dir"] &&
        error("Report output must not overwrite the source run directory")
    separator = Sys.iswindows() ? "\\" : "/"
    startswith(options["output-dir"], options["run-dir"] * separator) &&
        error("Report output must be outside the source run directory")
    options
end

function candidate_horizons(run_dir)
    horizons = Int[]
    for name in readdir(run_dir)
        matched = match(r"^day_(\d+)_seed_", name)
        matched === nothing && continue
        isdir(joinpath(run_dir, name)) || continue
        push!(horizons, parse(Int, matched.captures[1]))
    end
    sort!(unique!(horizons))
end

function nested_value(object, path::AbstractString)
    value = object
    for key in split(path, '.')
        value isa AbstractDict && haskey(value, key) ||
            error("Cannot resolve path '$path' in candidate config")
        value = value[key]
    end
    value
end

function temporal_penalty(candidate, horizon, profile)
    temporal = get(profile, "temporal_parameters", Any[])
    isempty(temporal) && return 0.0
    jumps = Float64[]
    reversals = Float64[]
    for parameter in temporal
        modulation = nested_value(candidate, parameter["path"])
        params = modulation["params"]
        times = Float64.(params["interval_times"])
        values = Float64.(params["interval_values"])
        index = searchsortedlast(times, horizon) + 1
        differences = diff(values[1:index])
        jump = isempty(differences) ? 0.0 : mean(abs.(differences))
        if length(differences) >= 2
            jump += mean(abs.(diff(differences)))
        end
        push!(jumps, jump)
        signs = sign.(filter(x -> abs(x) > 1e-12, differences))
        reversal = length(signs) < 2 ? 0.0 :
            count(i -> signs[i] != signs[i-1], 2:length(signs)) / (length(signs)-1)
        push!(reversals, reversal)
    end
    controls = get(profile, "temporal_constraints", Dict{String,Any}())
    smoothness_weight = Float64(get(controls, "smoothness_weight", 0.0))
    reversal_weight = Float64(get(controls, "reversal_weight", 0.0))
    smoothness_weight * mean(jumps) + reversal_weight * mean(reversals)
end

function candidate_scores(run_dir, horizon, profile)
    results = NamedTuple[]
    for name in candidate_directories(run_dir, horizon)
        directory = joinpath(run_dir, name)
        report_path = joinpath(directory, "evaluation.json")
        config_path = joinpath(directory, "config_candidate.json")
        output_path = joinpath(directory, "output_daily.jld2")
        isfile(report_path) && isfile(config_path) && isfile(output_path) &&
            filesize(output_path) > 0 || continue
        report = try
            JSON.parsefile(report_path)
        catch
            continue
        end
        get(report, "status", "") == "completed" || continue
        candidate = try
            JSON.parsefile(config_path)
        catch
            continue
        end
        data_score = Float64(report["score"])
        penalty = temporal_penalty(candidate, horizon, profile)
        push!(results, (
            run=name,
            directory=directory,
            output=output_path,
            completed_at=stat(report_path).mtime,
            objective=data_score + penalty,
            data_score=data_score,
            penalty=penalty,
        ))
    end
    results
end

best_run(results, horizon) = begin
    isempty(results) && error("No completed day-$horizon run with a usable output_daily.jld2")
    first(sort!(results; by=result -> result.objective))
end

function checkpoint_exists(run_dir, horizon)
    checkpoint_dir = joinpath(run_dir, "checkpoints")
    isdir(checkpoint_dir) || return false
    any(name -> endswith(name, "_day_$(horizon).jls"), readdir(checkpoint_dir))
end

function candidate_directories(run_dir, horizon)
    prefix = "day_$(horizon)_seed_"
    filter(name -> startswith(name, prefix) && isdir(joinpath(run_dir, name)),
           readdir(run_dir))
end

function candidate_counts(run_dir, horizon, stable_candidates)
    stable_names = Set(candidate.run for candidate in stable_candidates)
    completed = failed = unfinished = 0
    for name in candidate_directories(run_dir, horizon)
        directory = joinpath(run_dir, name)
        report_path = joinpath(directory, "evaluation.json")
        if !isfile(report_path)
            unfinished += 1
            continue
        end
        report = try
            JSON.parsefile(report_path)
        catch
            unfinished += 1
            continue
        end
        status = get(report, "status", "")
        output_path = joinpath(directory, "output_daily.jld2")
        if status == "failed"
            failed += 1
        elseif status == "completed" && name in stable_names &&
               isfile(output_path) && filesize(output_path) > 0
            completed += 1
        else
            unfinished += 1
        end
    end
    (total=completed + failed + unfinished,
     completed=completed, failed=failed, unfinished=unfinished)
end

function gt_file_mapping(source_dir)
    mappings = [
        ("daily_detections.csv",
         ["daily_age_total_detections.csv", "daily_detections.csv"]),
        ("daily_deaths.csv",
         ["daily_age_total_deaths.csv", "daily_deaths.csv"]),
        ("daily_hospitalizations.csv", ["daily_hospitalizations.csv"]),
    ]
    for (age_key, _) in TrajectoryVisualization.AGE_BANDS
        for event in ("detections", "deaths")
            name = "daily_age_$(age_key)_$(event).csv"
            push!(mappings, (name, [name]))
        end
    end

    resolved = Pair{String,String}[]
    missing = String[]
    for (destination, candidates) in mappings
        source = findfirst(name -> isfile(joinpath(source_dir, name)), candidates)
        if source === nothing
            push!(missing, destination)
        else
            push!(resolved, destination => candidates[source])
        end
    end
    isempty(missing) || error(
        "Ground-truth directory is missing required files: $(join(missing, ", "))",
    )
    resolved
end

function prepare_gt_alias(source_dir, target_dir)
    mappings = gt_file_mapping(source_dir)
    signatures = String[]
    for (destination, source) in mappings
        source_path = joinpath(source_dir, source)
        cp(source_path, joinpath(target_dir, destination); force=true)
        push!(signatures, "$destination=$source:$(filesize(source_path)):$(stat(source_path).mtime)")
    end
    join(signatures, "|")
end

file_signature(path) = "$(filesize(path)):$(stat(path).mtime)"

function dashboard_metadata(candidate, profile_path, gt_source, gt_signature; include_png=true)
    visualizer_path = joinpath(@__DIR__, "visualize_run.jl")
    Dict{String,Any}(
        "selected_run" => candidate.run,
        "objective" => candidate.objective,
        "data_score" => candidate.data_score,
        "temporal_penalty" => candidate.penalty,
        "output_path" => candidate.output,
        "output_signature" => file_signature(candidate.output),
        "profile_path" => profile_path,
        "profile_signature" => file_signature(profile_path),
        "gt_path" => gt_source,
        "gt_signature" => gt_signature,
        "visualizer_signature" => file_signature(visualizer_path),
        "report_signature" => file_signature(joinpath(@__DIR__, "refresh_run_report.jl")),
        "include_png" => include_png,
    )
end

function reusable_dashboard(directory, metadata; include_png=true)
    metadata_path = joinpath(directory, "report_metadata.json")
    isfile(metadata_path) || return false
    all(name -> isfile(joinpath(directory, name)) && filesize(joinpath(directory, name)) > 0,
        dashboard_files(include_png)) || return false
    saved = try
        JSON.parsefile(metadata_path)
    catch
        return false
    end
    all(get(saved, key, nothing) == value for (key, value) in metadata)
end

function write_dashboard_metadata(path, metadata)
    open(path, "w") do io
        JSON.print(io, metadata, 2)
        println(io)
    end
end

escape_html(text) = replace(
    string(text),
    "&" => "&amp;",
    "<" => "&lt;",
    ">" => "&gt;",
    "\"" => "&quot;",
    "'" => "&#39;",
)

csv_escape(value) = "\"" * replace(string(value), "\"" => "\"\"") * "\""

function stage_status(run_dir, horizon, counts)
    checkpoint = checkpoint_exists(run_dir, horizon)
    notes = String[]
    counts.failed > 0 && push!(notes, "$(counts.failed) failed")
    counts.unfinished > 0 && push!(notes, "$(counts.unfinished) unfinished")
    if checkpoint
        isempty(notes) ? "checkpoint available" :
            "checkpoint available; $(join(notes, ", "))"
    else
        details = ["$(counts.completed) completed"]
        append!(details, notes)
        "in progress; $(join(details, ", "))"
    end
end

function write_summary_csv(path, rows)
    open(path, "w") do io
        println(io, join(SUMMARY_COLUMNS, ","))
        for row in rows
            candidate = row.selected
            values = if candidate === nothing
                (row.horizon, row.counts.completed, "", "", "", "", row.stage)
            else
                (row.horizon, row.counts.completed,
                 @sprintf("%.6f", candidate.objective),
                 @sprintf("%.6f", candidate.data_score),
                 @sprintf("%.6f", candidate.penalty),
                 candidate.run, row.stage)
            end
            println(io, join(csv_escape.(values), ","))
        end
    end
end

function html_style()
    """
    body{font:16px/1.5 system-ui,-apple-system,"Segoe UI",sans-serif;margin:24px auto;max-width:1500px;padding:0 18px;background:#f5f7f8;color:#263238}
    section,article{background:#fff;border:1px solid #dce3e7;border-radius:10px;padding:18px;margin:18px 0}
    h1,h2,h3{line-height:1.2}.note{background:#edf6fb;border-left:4px solid #3281a1;padding:12px 16px}
    .warning{background:#fff5df;border-left:4px solid #d99a26;padding:12px 16px}
    img{max-width:100%;height:auto;display:block}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(420px,1fr));gap:16px}
    .candidate{margin:0}.candidate img{width:100%}.button,a{color:#145c78}
    .button{display:inline-block;border:1px solid #b8c8d2;border-radius:6px;padding:7px 12px;text-decoration:none}
    .table-wrap{overflow-x:auto}table{width:100%;border-collapse:collapse;min-width:760px}
    th,td{padding:8px;border-bottom:1px solid #e5e9ec;text-align:left;vertical-align:top}
    code{font-size:.9em;overflow-wrap:anywhere}
    @media(max-width:600px){.grid{grid-template-columns:1fr}body{margin:10px auto;padding:0 10px}}
    """
end

function write_candidate_scores_csv(path, candidates_by_horizon)
    open(path, "w") do io
        println(io, "horizon,candidate_order,completed_at,data_score,temporal_penalty,objective_score,best_objective_so_far,run")
        for horizon in sort!(collect(keys(candidates_by_horizon)))
            candidates = sort!(
                copy(candidates_by_horizon[horizon]);
                by=candidate -> (candidate.completed_at, candidate.run),
            )
            best_so_far = Inf
            for (order, candidate) in enumerate(candidates)
                best_so_far = min(best_so_far, candidate.objective)
                completed_at = Dates.format(
                    Dates.unix2datetime(candidate.completed_at),
                    dateformat"yyyy-mm-dd HH:MM:SS",
                )
                println(io, join((
                    horizon, order, completed_at,
                    @sprintf("%.6f", candidate.data_score),
                    @sprintf("%.6f", candidate.penalty),
                    @sprintf("%.6f", candidate.objective),
                    @sprintf("%.6f", best_so_far), candidate.run,
                ), ","))
            end
        end
    end
end

function write_best_comparison_csv(path, horizons, selected, series_by_horizon, gt)
    max_horizon = maximum(horizons)
    columns = ["day", "gt_detections"]
    append!(columns, ["sim$(horizon)_detections" for horizon in horizons])
    push!(columns, "gt_deaths")
    append!(columns, ["sim$(horizon)_deaths" for horizon in horizons])
    detection_gt = TrajectoryVisualization.trailing_mean(gt["daily_detections"])
    death_gt = TrajectoryVisualization.trailing_mean(gt["daily_deaths"])
    simulations = Dict{Tuple{Int,String},Vector{Float64}}()
    for (horizon, key) in ((h, "daily_detections") for h in horizons)
        values = TrajectoryVisualization.trailing_mean(series_by_horizon[horizon][key])
        length(values) >= horizon || error("Day-$horizon detections output is shorter than its horizon")
        simulations[(horizon, "detections")] = values[1:horizon]
    end
    for (horizon, key) in ((h, "daily_deaths") for h in horizons)
        values = TrajectoryVisualization.trailing_mean(series_by_horizon[horizon][key])
        length(values) >= horizon || error("Day-$horizon deaths output is shorter than its horizon")
        simulations[(horizon, "deaths")] = values[1:horizon]
    end
    open(path, "w") do io
        println(io, join(columns, ","))
        for day in 1:max_horizon
            row = [string(day), day <= length(detection_gt) ?
                   @sprintf("%.6f", detection_gt[day]) : ""]
            append!(row, [
                day <= horizons[index] ?
                @sprintf("%.6f", simulations[(horizons[index], "detections")][day]) : ""
                for index in eachindex(horizons)
            ])
            push!(row, day <= length(death_gt) ? @sprintf("%.6f", death_gt[day]) : "")
            append!(row, [
                day <= horizons[index] ?
                @sprintf("%.6f", simulations[(horizons[index], "deaths")][day]) : ""
                for index in eachindex(horizons)
            ])
            println(io, join(row, ","))
        end
    end
end

function best_metric_lines(horizons, selected, series_by_horizon, gt, event)
    key = "daily_$(event)"
    gt_values = TrajectoryVisualization.trailing_mean(gt[key])
    lines = NamedTuple[(
        label="Ground truth",
        color="#172b4d",
        values=gt_values[1:min(maximum(horizons), length(gt_values))],
        dash="7 4",
    )]
    colors = ["#147d92", "#e19a28", "#ba4a4a", "#7357a6", "#2b6cb0",
              "#25855a", "#b83252", "#607d8b", "#c65d2e", "#9467bd"]
    for (index, horizon) in enumerate(horizons)
        values = TrajectoryVisualization.trailing_mean(series_by_horizon[horizon][key])
        length(values) >= horizon || error("Day-$horizon $event output is shorter than its horizon")
        candidate = selected[horizon]
        push!(lines, (
            label="Day $horizon best (obj $(@sprintf("%.3f", candidate.objective)))",
            color=colors[mod1(index, length(colors))],
            values=values[1:horizon],
            dash="",
        ))
    end
    lines
end

function write_overview_figures(output_dir, prefix, horizons, selected, series_by_horizon, gt;
                                include_png=true)
    detection_svg = joinpath(output_dir, "$(prefix)_best_detections_vs_gt.svg")
    death_svg = joinpath(output_dir, "$(prefix)_best_deaths_vs_gt.svg")
    detection_png = joinpath(output_dir, "$(prefix)_best_detections_vs_gt.png")
    death_png = joinpath(output_dir, "$(prefix)_best_deaths_vs_gt.png")
    TrajectoryVisualization.write_figure_svg(
        detection_svg, "Best detections by horizon vs scoring ground truth",
        best_metric_lines(horizons, selected, series_by_horizon, gt, "detections"),
        "Detections per day", "best-detections-vs-gt",
    )
    TrajectoryVisualization.write_figure_svg(
        death_svg, "Best deaths by horizon vs scoring ground truth",
        best_metric_lines(horizons, selected, series_by_horizon, gt, "deaths"),
        "Deaths per day", "best-deaths-vs-gt",
    )
    if include_png
        converter = Sys.which("rsvg-convert")
        converter === nothing && error("PNG export needs rsvg-convert (librsvg); pass --no-png to skip PNGs.")
        run(`$converter -o $detection_png $detection_svg`)
        run(`$converter -o $death_png $death_svg`)
        all(path -> isfile(path) && filesize(path) > 0,
            (detection_png, death_png)) ||
            error("Could not render overview PNGs")
    end
    write_best_comparison_csv(
        joinpath(output_dir, "$(prefix)_best_runs_vs_gt_daily.csv"),
        horizons, selected, series_by_horizon, gt,
    )
end

function write_report_html(path, options, rows, stable_horizons, prefix, latest_checkpoint;
                           include_png=true)
    run_dir = options["run-dir"]
    gt_source = options["gt-dir"]
    latest_horizon = maximum(row.horizon for row in rows)
    latest = only(filter(row -> row.horizon == latest_horizon, rows))
    timestamp = Dates.format(now(), dateformat"yyyy-mm-dd HH:MM:SS")
    note = "Refreshed $timestamp from $(run_dir). No simulations were replayed. " *
           "Aggregate detection/death overlays use scorer GT totals when available. " *
           "All daily_variant_* curves are excluded."
    warning = if !checkpoint_exists(run_dir, latest_horizon)
        "Day $latest_horizon is in progress: $(latest.counts.completed) completed, " *
        "$(latest.counts.failed) failed, $(latest.counts.unfinished) unfinished. " *
        (latest_checkpoint === nothing ? "No checkpoint is available yet." :
         "Latest checkpoint is day $latest_checkpoint.")
    else
        "Latest discovered horizon is day $latest_horizon; its checkpoint is available."
    end

    table_rows = IOBuffer()
    cards = IOBuffer()
    for row in rows
        candidate = row.selected
        cells = if candidate === nothing
            "<td>—</td><td>—</td><td>—</td>"
        else
            "<td>$(@sprintf("%.6f", candidate.objective))</td>" *
            "<td>$(@sprintf("%.6f", candidate.data_score))</td>" *
            "<td>$(@sprintf("%.6f", candidate.penalty))</td>"
        end
        println(table_rows,
            "<tr><td>Day $(row.horizon)</td><td>$(row.counts.completed)</td>" *
            cells * "<td>$(escape_html(row.stage))</td></tr>")
        candidate === nothing && continue
        dashboard = "dashboards/day_$(row.horizon)/trajectory_dashboard"
        stable_count = row.counts.completed
        status = checkpoint_exists(run_dir, row.horizon) ?
            "stable completed candidate" : "best completed candidate so far; stage in progress"
        plural = stable_count == 1 ? "" : "s"
        dashboard_asset = dashboard * (include_png ? ".png" : ".svg")
        println(cards,
            """<article class="candidate"><h3>Day $(row.horizon) · objective $(@sprintf("%.6f", candidate.objective))</h3>""",
            """<p>$stable_count stable completed candidate$plural · $(escape_html(status)) · best run <code>$(escape_html(candidate.run))</code></p>""",
            """<a href="$dashboard_asset"><img src="$dashboard_asset" alt="Best day $(row.horizon) trajectory dashboard"></a>""",
            """<p><a class="button" href="$(dashboard).html">Open interactive dashboard</a></p></article>""")
    end

    inputs = "inputs"
    graph_section = if isempty(stable_horizons)
        "<section><h2>Best runs vs scoring ground truth</h2>" *
        "<p>No completed candidate outputs are available yet.</p></section>"
    else
        detections = "$(inputs)/$(prefix)_best_detections_vs_gt"
        deaths = "$(inputs)/$(prefix)_best_deaths_vs_gt"
        image_extension = include_png ? ".png" : ".svg"
        scores = "$(inputs)/$(prefix)_candidate_scores.csv"
        daily = "$(inputs)/$(prefix)_best_runs_vs_gt_daily.csv"
        """<section><h2>Best completed runs vs scoring ground truth</h2>
        <p>Daily detections and deaths use trailing 7-day averages; each simulation ends at its fitted horizon.</p>
        <div class="grid"><article><h3>Detections</h3><a href="$(detections)$(image_extension)"><img src="$(detections)$(image_extension)" alt="Best detections by horizon versus ground truth"></a><p><a href="$(detections).svg">SVG</a></p></article>
        <article><h3>Deaths</h3><a href="$(deaths)$(image_extension)"><img src="$(deaths)$(image_extension)" alt="Best deaths by horizon versus ground truth"></a><p><a href="$(deaths).svg">SVG</a></p></article></div>
        <p><a href="$(daily)" download>Daily comparison CSV</a> · <a href="$(scores)" download>Candidate score CSV</a></p></section>"""
    end

    open(path, "w") do io
        println(io, "<!doctype html><html lang=\"en\"><head><meta charset=\"utf-8\">")
        println(io, "<meta name=\"viewport\" content=\"width=device-width,initial-scale=1\">")
        println(io, "<title>$(escape_html(options["title"])) · run report</title>")
        println(io, "<style>$(html_style())</style></head><body>")
        println(io, "<h1>$(escape_html(options["title"]))</h1>")
        println(io, "<p class=\"note\">$(escape_html(note)) Source: <code>$(escape_html(run_dir))</code>. " *
                    "Scorer GT: <code>$(escape_html(gt_source))</code>.</p>")
        println(io, "<p class=\"warning\">$(escape_html(warning))</p>")
        println(io, "<section><h2>Optimizer progress</h2>")
        println(io, "<p>Objective is profile score plus temporal penalty (lower is better). " *
                    "Charts include completed saved outputs only.</p>")
        println(io, "<div class=\"table-wrap\"><table><thead><tr>" *
                    "<th>Horizon</th><th>Completed candidates</th><th>Best objective</th>" *
                    "<th>Data score</th><th>Temporal penalty</th><th>Stage status</th>" *
                    "</tr></thead><tbody>")
        write(io, String(take!(table_rows)))
        println(io, "</tbody></table></div>")
        println(io, "<p><a href=\"partial_candidate_summary.csv\">Download candidate summary CSV</a></p></section>")
        println(io, graph_section)
        println(io, "<section><h2>Best interactive trajectory per horizon</h2><div class=\"grid\">")
        write(io, String(take!(cards)))
        println(io, "</div></section></body></html>")
    end
end

function refresh_report(args)
    options = parse_report_arguments(args)
    include_png = options["include-png"]
    include_png && Sys.which("rsvg-convert") === nothing &&
        error("PNG export needs rsvg-convert (librsvg); install it or pass --no-png.")

    run_dir = options["run-dir"]
    output_dir = options["output-dir"]
    mkpath(output_dir)
    inputs_dir = joinpath(output_dir, "inputs")
    dashboards_dir = joinpath(output_dir, "dashboards")
    mkpath(inputs_dir)
    mkpath(dashboards_dir)

    profile = TOML.parsefile(options["profile"])
    horizons = candidate_horizons(run_dir)
    isempty(horizons) && error("No day_<horizon>_seed_* candidate directories found in $run_dir")
    candidates_by_horizon = Dict(
        horizon => candidate_scores(run_dir, horizon, profile)
        for horizon in horizons
    )
    stable_horizons = filter(horizon -> !isempty(candidates_by_horizon[horizon]), horizons)
    selected = Dict(
        horizon => best_run(candidates_by_horizon[horizon], horizon)
        for horizon in stable_horizons
    )
    rows = NamedTuple[]
    for horizon in horizons
        results = candidates_by_horizon[horizon]
        counts = candidate_counts(run_dir, horizon, results)
        push!(rows, (
            horizon=horizon,
            counts=counts,
            stage=stage_status(run_dir, horizon, counts),
            selected=get(selected, horizon, nothing),
        ))
    end

    prefix = replace(basename(normpath(run_dir)), r"[^A-Za-z0-9_-]" => "_")
    rendered = 0
    reused = 0
    write_candidate_scores_csv(
        joinpath(inputs_dir, "$(prefix)_candidate_scores.csv"),
        candidates_by_horizon,
    )
    mktempdir() do gt_alias_dir
        gt_signature = prepare_gt_alias(options["gt-dir"], gt_alias_dir)
        gt = TrajectoryVisualization.read_ground_truth_data(gt_alias_dir)
        if !isempty(stable_horizons)
            series_by_horizon = Dict(
                horizon => TrajectoryVisualization.read_trajectory(
                    selected[horizon].output, 1; include_variants=false,
                )
                for horizon in stable_horizons
            )
            write_overview_figures(
                inputs_dir, prefix, stable_horizons, selected,
                series_by_horizon, gt; include_png=include_png,
            )
        end

        for horizon in stable_horizons
            candidate = selected[horizon]
            dashboard_dir = joinpath(dashboards_dir, "day_$(horizon)")
            metadata = dashboard_metadata(
                candidate, options["profile"], options["gt-dir"], gt_signature;
                include_png=include_png,
            )
            if !options["force"] &&
               reusable_dashboard(dashboard_dir, metadata; include_png=include_png)
                reused += 1
                println("Reusing day-$horizon dashboard ($(candidate.run))")
                continue
            end
            mkpath(dashboard_dir)
            visualizer_args = [
                candidate.directory,
                "--output-dir", dashboard_dir,
                "--gt-dir", gt_alias_dir,
                "--exclude-variants",
            ]
            include_png || push!(visualizer_args, "--no-png")
            TrajectoryVisualization.main(visualizer_args)
            write_dashboard_metadata(
                joinpath(dashboard_dir, "report_metadata.json"), metadata,
            )
            rendered += 1
        end
    end

    write_summary_csv(joinpath(output_dir, "partial_candidate_summary.csv"), rows)
    checkpoints = filter(horizon -> checkpoint_exists(run_dir, horizon), horizons)
    latest_checkpoint = isempty(checkpoints) ? nothing : maximum(checkpoints)
    write_report_html(
        joinpath(output_dir, "index.html"), options, rows,
        stable_horizons, prefix, latest_checkpoint; include_png=include_png,
    )
    latest = last(rows)
    println("Report: ", joinpath(output_dir, "index.html"))
    println("Stable horizons: ", length(stable_horizons), "/", length(horizons))
    println("Dashboards rendered: $rendered; reused: $reused")
    println("Latest horizon: day $(latest.horizon) ($(latest.stage))")
    include_png || println("PNG generation skipped; report uses HTML and SVG.")
    println("No simulations were launched; source run artifacts were read only.")
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    RunReport.refresh_report(ARGS)
end
