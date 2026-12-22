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
    "temporal_penalty", "dark_figure", "recent_dark_figure",
    "dark_figure_status",
    "selected_run", "stage_status",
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

    --run-dir should contain day_<horizon>_seed_* directories, or point to a fit/
    directory containing slurm_day_<horizon>_round_*/candidate_* directories.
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
        isdir(joinpath(run_dir, name)) || continue
        direct = match(r"^day_(\d+)_seed_", name)
        batch = match(r"^slurm_day_(\d+)_round_\d+(?:_|$)", name)
        matched = direct === nothing ? batch : direct
        matched === nothing || push!(horizons, parse(Int, matched.captures[1]))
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

function candidate_group_key(name)
    replicate = match(r"^(candidate_\d+)_replicate_\d+_seed_\d+$", basename(name))
    replicate === nothing ? name : joinpath(dirname(name), replicate.captures[1])
end

function dark_figure_ratio(report; recent=false)
    dark_figure = get(report, "dark_figure", nothing)
    dark_figure isa AbstractDict || return nothing
    if recent
        dark_figure = get(dark_figure, "recent", nothing)
        dark_figure isa AbstractDict || return nothing
    end
    ratio = get(dark_figure, "ratio", nothing)
    ratio isa Real && isfinite(Float64(ratio)) ? Float64(ratio) : nothing
end

function candidate_scores(run_dir, horizon, profile)
    names_by_group = Dict{String,Vector{String}}()
    records_by_group = Dict{String,Vector{NamedTuple}}()
    for name in candidate_directories(run_dir, horizon)
        group = candidate_group_key(name)
        push!(get!(names_by_group, group, String[]), name)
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
        record = (
            run=name,
            directory=directory,
            output=output_path,
            completed_at=stat(report_path).mtime,
            data_score=data_score,
            dark_figure=dark_figure_ratio(report),
            recent_dark_figure=dark_figure_ratio(report; recent=true),
            config=candidate,
        )
        push!(get!(records_by_group, group, NamedTuple[]), record)
    end

    results = NamedTuple[]
    for group in sort!(collect(keys(records_by_group)))
        records = records_by_group[group]
        scores = [record.data_score for record in records]
        median_score = median(scores)
        representative = records[argmin(abs.(scores .- median_score))]
        dark_figures = Float64[
            record.dark_figure for record in records
            if record.dark_figure !== nothing
        ]
        median_dark_figure = isempty(dark_figures) ? nothing : median(dark_figures)
        recent_dark_figures = Float64[
            record.recent_dark_figure for record in records
            if record.recent_dark_figure !== nothing
        ]
        median_recent_dark_figure = isempty(recent_dark_figures) ? nothing :
            median(recent_dark_figures)
        penalty = median([
            temporal_penalty(record.config, horizon, profile) for record in records
        ])
        push!(results, (
            run=representative.run,
            directory=representative.directory,
            output=representative.output,
            completed_at=maximum(record.completed_at for record in records),
            objective=median_score + penalty,
            data_score=median_score,
            dark_figure=median_dark_figure,
            recent_dark_figure=median_recent_dark_figure,
            dark_figure_status=median_dark_figure === nothing ? "not recorded" :
                2.5 <= median_dark_figure <= 4.0 ? "within target" : "outside target",
            penalty=penalty,
            completed_replicates=length(records),
            expected_replicates=length(names_by_group[group]),
            replicate_runs=[record.run for record in records],
        ))
    end
    results
end

function selected_strain_statistics(selected, horizons)
    rows = NamedTuple[]
    for horizon in horizons
        candidate = selected[horizon]
        series = TrajectoryVisualization.read_trajectory(
            candidate.output, 1; include_variants=true,
        )
        by_strain = Dict{String,Dict{String,Float64}}()
        for (key, values) in series
            match_result = match(r"^daily_variant_(detections|deaths)_(.+)$", key)
            match_result === nothing && continue
            measure, strain = match_result.captures
            stop = min(horizon, length(values))
            total = sum(@view values[1:stop])
            get!(by_strain, strain, Dict{String,Float64}())[measure] = total
        end
        for strain in sort!(collect(keys(by_strain)))
            totals = by_strain[strain]
            push!(rows, (
                horizon=horizon,
                strain=strain,
                detections=get(totals, "detections", 0.0),
                deaths=get(totals, "deaths", 0.0),
                run=candidate.run,
            ))
        end
    end
    rows
end

function write_strain_statistics_csv(path, rows)
    open(path, "w") do io
        println(io, "horizon,strain,detections,deaths,selected_run")
        for row in rows
            println(io, join(csv_escape.((row.horizon, row.strain,
                @sprintf("%.0f", row.detections), @sprintf("%.0f", row.deaths),
                row.run)), ","))
        end
    end
end

function collect_attack_rates!(rows, value, source, path="")
    if value isa AbstractDict
        for (key, child) in value
            key_string = string(key)
            child_path = isempty(path) ? key_string : "$path.$key_string"
            normalized_key = lowercase(replace(key_string, r"[^A-Za-z0-9]" => ""))
            if endswith(normalized_key, "attackrate") &&
               child isa Real && isfinite(Float64(child))
                push!(rows, (source=source, metric_path=child_path,
                             attack_rate=Float64(child)))
            end
            collect_attack_rates!(rows, child, source, child_path)
        end
    elseif value isa AbstractVector
        for (index, child) in enumerate(value)
            collect_attack_rates!(rows, child, source, "$path[$index]")
        end
    end
    rows
end

function saved_household_attack_rates(run_dir)
    run_root = dirname(normpath(run_dir))
    screen_dir = joinpath(run_root, "screen")
    paths = String[]
    for name in ("screen_result.json", "starting_point_result.json", "grid_result.json")
        path = joinpath(run_root, name)
        isfile(path) && push!(paths, path)
    end
    if isdir(screen_dir)
        for (directory, _, filenames) in walkdir(screen_dir), filename in filenames
            endswith(lowercase(filename), ".json") &&
                push!(paths, joinpath(directory, filename))
        end
    end
    rows = NamedTuple[]
    for path in sort!(unique(paths))
        data = try
            JSON.parsefile(path)
        catch
            continue
        end
        source = relpath(path, run_root)
        collect_attack_rates!(rows, data, source)
    end
    rows
end

function candidate_household_attack_rates(run_dir)
    rows = NamedTuple[]
    for (directory, _, filenames) in walkdir(run_dir)
        "household_attack_rate.json" in filenames || continue
        path = joinpath(directory, "household_attack_rate.json")
        data = try
            JSON.parsefile(path)
        catch
            continue
        end
        data isa AbstractDict || continue
        source = relpath(path, run_dir)
        horizon = nothing
        for part in splitpath(relpath(directory, run_dir))
            match_result = match(r"^slurm_day_(\d+)_round_", part)
            if match_result === nothing
                match_result = match(r"^day_(\d+)_seed_", part)
            end
            if match_result !== nothing
                horizon = parse(Int, match_result.captures[1])
                break
            end
        end
        if horizon === nothing
            saved_horizon = get(data, "horizon", nothing)
            saved_horizon isa Integer && (horizon = Int(saved_horizon))
        end
        horizon === nothing && continue

        trajectories = get(data, "trajectories", nothing)
        trajectories isa AbstractVector || continue
        for (index, trajectory) in enumerate(trajectories)
            trajectory isa AbstractDict || continue
            trajectory_id = string(get(trajectory, "trajectory_id", index))
            for (unit_key, population) in (("households", "Households"),
                                           ("care_units", "Care units"))
                metrics = get(trajectory, unit_key, nothing)
                metrics isa AbstractDict || continue
                rate = finite_number(get(metrics, "attack_rate", nothing))
                (rate === nothing || !(0.0 <= rate <= 1.0)) && continue
                count_value = key -> finite_number(get(metrics, key, nothing))
                push!(rows, (
                    horizon=horizon,
                    source=source,
                    candidate=basename(directory),
                    trajectory_id=trajectory_id,
                    population=population,
                    attack_rate=rate,
                    households=count_value("households"),
                    contacts=count_value("contacts"),
                    secondary_cases=count_value("secondary_cases"),
                    direct_cases=count_value("direct_cases"),
                    later_generation_cases=count_value("later_generation_cases"),
                    households_without_spread=count_value("households_without_spread"),
                    excluded_recent_households=count_value("excluded_recent_households"),
                    excluded_non_single_introductions=count_value("excluded_non_single_introductions"),
                ))
            end
        end
    end
    sort!(rows; by=row -> (row.horizon, row.source, row.trajectory_id, row.population))
end

function summarize_candidate_household_attack_rates(rows)
    by_output = Dict{Tuple{Int,String,String},Vector{Float64}}()
    for row in rows
        push!(get!(by_output, (row.horizon, row.population, row.source), Float64[]),
              row.attack_rate)
    end
    by_horizon = Dict{Tuple{Int,String},Vector{Float64}}()
    for ((horizon, population, _), rates) in by_output
        push!(get!(by_horizon, (horizon, population), Float64[]), median(rates))
    end
    summaries = [
        (
            horizon=horizon,
            population=population,
            evaluations=length(rates),
            median_attack_rate=median(rates),
            min_attack_rate=minimum(rates),
            max_attack_rate=maximum(rates),
        )
        for ((horizon, population), rates) in by_horizon
    ]
    sort!(summaries; by=row -> (row.horizon, row.population))
end

finite_number(value) =
    value isa Real && isfinite(Float64(value)) ? Float64(value) : nothing

function saved_screen_dark_figures(run_dir)
    screen_dir = joinpath(dirname(normpath(run_dir)), "screen")
    isdir(screen_dir) || return NamedTuple[]
    rows = NamedTuple[]
    for (directory, _, filenames) in walkdir(screen_dir), filename in filenames
        filename == "evaluation.json" || continue
        path = joinpath(directory, filename)
        data = try
            JSON.parsefile(path)
        catch
            continue
        end
        dark_figure = get(data, "dark_figure", nothing)
        dark_figure isa AbstractDict || continue
        ratio = finite_number(get(dark_figure, "ratio", nothing))
        ratio === nothing && continue
        recent = get(dark_figure, "recent", nothing)
        recent = recent isa AbstractDict ? recent : Dict{String,Any}()
        horizon_match = match(r"day_(\d+)(?:[/\\]|_)", path)
        horizon_match === nothing && continue
        push!(rows, (
            horizon=parse(Int, horizon_match.captures[1]),
            ratio=ratio,
            recent_ratio=finite_number(get(recent, "ratio", nothing)),
            status=string(get(dark_figure, "status", "not recorded")),
            recent_status=string(get(recent, "status", "not recorded")),
            infections=finite_number(get(dark_figure, "infections", nothing)),
            detections=finite_number(get(dark_figure, "detections", nothing)),
            source=relpath(path, dirname(screen_dir)),
        ))
    end
    sort!(rows; by=row -> (row.horizon, row.source))
end

function write_screen_dark_figure_csv(path, rows)
    optional(value) = value === nothing ? "" : @sprintf("%.6f", value)
    open(path, "w") do io
        println(io, "horizon,dark_figure,recent_dark_figure,status,recent_status,infections,detections,source")
        for row in rows
            println(io, join(csv_escape.((row.horizon, optional(row.ratio),
                optional(row.recent_ratio), row.status, row.recent_status,
                optional(row.infections), optional(row.detections), row.source)), ","))
        end
    end
end

function write_household_attack_rates_csv(path, rows)
    open(path, "w") do io
        println(io, "source,metric_path,household_attack_rate")
        for row in rows
            println(io, join(csv_escape.((row.source, row.metric_path,
                @sprintf("%.6f", row.attack_rate))), ","))
        end
    end
end

function write_candidate_household_attack_rates_csv(path, rows)
    optional(value) = value === nothing ? "" : @sprintf("%.0f", value)
    open(path, "w") do io
        println(io, "horizon,candidate,trajectory_id,population,attack_rate,households,contacts," *
                    "secondary_cases,direct_cases,later_generation_cases,households_without_spread," *
                    "excluded_recent_households,excluded_non_single_introductions,source")
        for row in rows
            values = (
                row.horizon, row.candidate, row.trajectory_id, row.population,
                @sprintf("%.6f", row.attack_rate), optional(row.households),
                optional(row.contacts), optional(row.secondary_cases),
                optional(row.direct_cases), optional(row.later_generation_cases),
                optional(row.households_without_spread),
                optional(row.excluded_recent_households),
                optional(row.excluded_non_single_introductions), row.source,
            )
            println(io, join(csv_escape.(values), ","))
        end
    end
end

function write_candidate_household_attack_rate_svg(path, summaries)
    isempty(summaries) && return false
    horizons = sort!(unique(row.horizon for row in summaries))
    summary_by_key = Dict((row.horizon, row.population) => row for row in summaries)
    width, left, right = 1100, 190, 900
    top, row_height = 92, 62
    height = top + length(horizons) * row_height + 48
    maximum_rate = min(1.0, max(0.5,
        ceil(maximum(row.max_attack_rate for row in summaries) * 10) / 10))
    plot_width = right - left
    open(path, "w") do io
        println(io, """<svg xmlns="http://www.w3.org/2000/svg" role="img" aria-labelledby="title desc" width="$width" height="$height" viewBox="0 0 $width $height">""")
        println(io, """<title id="title">Household attack rates by horizon</title>""")
        println(io, """<desc id="desc">Median saved household and care-unit attack rates across candidate outputs for each horizon.</desc>""")
        println(io, """<rect width="100%" height="100%" fill="#fff"/>""")
        println(io, """<text x="24" y="32" font-family="sans-serif" font-size="22" font-weight="700">Median attack rate across saved candidate outputs</text>""")
        println(io, """<circle cx="705" cy="61" r="7" fill="#2563eb"/><text x="720" y="66" font-family="sans-serif" font-size="14">Households</text>""")
        println(io, """<circle cx="845" cy="61" r="7" fill="#d97706"/><text x="860" y="66" font-family="sans-serif" font-size="14">Care units</text>""")
        for tick_index in 0:5
            rate = maximum_rate * tick_index / 5
            x = left + plot_width * tick_index / 5
            println(io, """<line x1="$x" y1="$(top - 12)" x2="$x" y2="$(height - 28)" stroke="#e2e8f0"/>""")
            println(io, """<text x="$x" y="$(top - 22)" text-anchor="middle" font-family="sans-serif" font-size="12" fill="#475569">$(@sprintf("%.0f%%", 100 * rate))</text>""")
        end
        for (horizon_index, horizon) in enumerate(horizons)
            group_top = top + (horizon_index - 1) * row_height
            println(io, """<text x="22" y="$(group_top + 25)" font-family="sans-serif" font-size="15" font-weight="600">Day $horizon</text>""")
            for (unit_index, population, color) in (
                (1, "Households", "#2563eb"), (2, "Care units", "#d97706"),
            )
                summary = get(summary_by_key, (horizon, population), nothing)
                summary === nothing && continue
                y = group_top + 13 + (unit_index - 1) * 24
                bar_width = plot_width * summary.median_attack_rate / maximum_rate
                println(io, """<rect x="$left" y="$y" width="$bar_width" height="14" rx="4" fill="$color"/>""")
                label_x = min(left + bar_width + 9, right - 3)
                println(io, """<text x="$label_x" y="$(y + 12)" font-family="sans-serif" font-size="13" fill="#263238">$(@sprintf("%.2f%% · n=%d", 100 * summary.median_attack_rate, summary.evaluations))</text>""")
            end
        end
        println(io, """</svg>""")
    end
    true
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
    directories = String[]
    for name in readdir(run_dir)
        path = joinpath(run_dir, name)
        isdir(path) || continue
        batch = match(r"^slurm_day_(\d+)_round_\d+(?:_|$)", name)
        if startswith(name, prefix)
            push!(directories, name)
        elseif batch !== nothing && parse(Int, batch.captures[1]) == horizon
            for candidate in readdir(path)
                startswith(candidate, "candidate_") || continue
                isdir(joinpath(path, candidate)) || continue
                push!(directories, joinpath(name, candidate))
            end
        end
    end
    sort!(directories)
end

function candidate_counts(run_dir, horizon, stable_candidates)
    stable_names = Set(
        run for candidate in stable_candidates for run in candidate.replicate_runs
    )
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
                (row.horizon, row.counts.completed, "", "", "", "", "", "",
                 "", row.stage)
            else
                (row.horizon, row.counts.completed,
                 @sprintf("%.6f", candidate.objective),
                 @sprintf("%.6f", candidate.data_score),
                 @sprintf("%.6f", candidate.penalty),
                 candidate.dark_figure === nothing ? "" :
                     @sprintf("%.6f", candidate.dark_figure),
                 candidate.recent_dark_figure === nothing ? "" :
                     @sprintf("%.6f", candidate.recent_dark_figure),
                 candidate.dark_figure_status, candidate.run, row.stage)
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
        println(io, "horizon,candidate_order,completed_at,data_score,temporal_penalty,objective_score,dark_figure,recent_dark_figure,dark_figure_status,completed_replicates,expected_replicates,best_objective_so_far,run")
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
                    candidate.dark_figure === nothing ? "" :
                        @sprintf("%.6f", candidate.dark_figure),
                    candidate.recent_dark_figure === nothing ? "" :
                        @sprintf("%.6f", candidate.recent_dark_figure),
                    candidate.dark_figure_status,
                    candidate.completed_replicates,
                    candidate.expected_replicates,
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
                           attack_rate_rows=NamedTuple[],
                           candidate_attack_summary=NamedTuple[],
                           candidate_attack_chart=nothing,
                           screen_dark_rows=NamedTuple[],
                           include_png=true)
    run_dir = options["run-dir"]
    gt_source = options["gt-dir"]
    latest_horizon = maximum(row.horizon for row in rows)
    latest = only(filter(row -> row.horizon == latest_horizon, rows))
    timestamp = Dates.format(now(), dateformat"yyyy-mm-dd HH:MM:SS")
    note = "Refreshed $timestamp from $(run_dir). No simulations were replayed. " *
           "Aggregate detection/death overlays use scorer GT totals when available. " *
           "Strain curves and cumulative per-strain detections/deaths are shown in each trajectory dashboard."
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
            "<td>—</td><td>—</td><td>—</td><td>—</td><td>—</td><td>—</td>"
        else
            "<td>$(@sprintf("%.6f", candidate.objective))</td>" *
            "<td>$(@sprintf("%.6f", candidate.data_score))</td>" *
            "<td>$(@sprintf("%.6f", candidate.penalty))</td>" *
            "<td>$(candidate.dark_figure === nothing ? "Not recorded" :
                @sprintf("%.4f", candidate.dark_figure))</td>" *
            "<td>$(candidate.recent_dark_figure === nothing ? "Not recorded" :
                @sprintf("%.4f", candidate.recent_dark_figure))</td>" *
            "<td>$(escape_html(candidate.dark_figure_status))</td>"
        end
        println(table_rows,
            "<tr><td>Day $(row.horizon)</td><td>$(row.counts.completed)</td>" *
            cells * "<td>$(escape_html(row.stage))</td></tr>")
        candidate === nothing && continue
        dashboard = "dashboards/day_$(row.horizon)/trajectory_dashboard"
        stable_count = row.counts.completed
        status = checkpoint_exists(run_dir, row.horizon) ?
            "stable completed output" : "best completed output so far; stage in progress"
        plural = stable_count == 1 ? "" : "s"
        dashboard_asset = dashboard * (include_png ? ".png" : ".svg")
        println(cards,
            """<article class="candidate"><h3>Day $(row.horizon) · objective $(@sprintf("%.6f", candidate.objective))</h3>""",
            """<p>$stable_count completed output$plural · $(escape_html(status)) · representative run <code>$(escape_html(candidate.run))</code></p>""",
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
    attack_table = IOBuffer()
    for row in attack_rate_rows
        println(attack_table,
            "<tr><td><code>$(escape_html(row.source))</code></td>" *
            "<td><code>$(escape_html(row.metric_path))</code></td>" *
            "<td>$(@sprintf("%.6f", row.attack_rate))</td></tr>")
    end
    attack_section = if isempty(attack_rate_rows)
        "<p>No saved household attack-rate values were found in the screening/grid JSON files. " *
        "This rate cannot be reconstructed from daily household-attribution aggregates.</p>"
    else
        """<div class="table-wrap"><table><thead><tr><th>Saved source</th><th>Metric</th>
        <th>Household attack rate</th></tr></thead><tbody>$(String(take!(attack_table)))</tbody></table></div>"""
    end
    attack_summary_by_key = Dict(
        (row.horizon, row.population) => row for row in candidate_attack_summary
    )
    candidate_attack_summary_table = IOBuffer()
    summary_rate_text = summary -> summary === nothing ? "Not recorded" :
        string(@sprintf("%.2f%%", 100 * summary.median_attack_rate),
               " (n=", summary.evaluations, ")")
    for horizon in sort!(unique(row.horizon for row in candidate_attack_summary))
        households = get(attack_summary_by_key, (horizon, "Households"), nothing)
        care_units = get(attack_summary_by_key, (horizon, "Care units"), nothing)
        println(candidate_attack_summary_table,
            "<tr><td>Day $horizon</td>" *
            "<td>$(summary_rate_text(households))</td>" *
            "<td>$(summary_rate_text(care_units))</td></tr>")
    end
    candidate_attack_chart_html = candidate_attack_chart === nothing ? "" :
        """<img src="$(candidate_attack_chart)" alt="Median household and care-unit attack rates by horizon">"""
    candidate_attack_section = if isempty(candidate_attack_summary)
        "<p>No candidate <code>household_attack_rate.json</code> files were found.</p>"
    else
        """<p>Median of saved candidate-level rates by horizon. Each candidate output contributes once; if it contains multiple trajectories, their median is used. The rate uses the saved single-introduction, 14-day follow-up calculation.</p>
        $(candidate_attack_chart_html)
        <div class="table-wrap"><table><thead><tr><th>Horizon</th><th>Household median</th><th>Care-unit median</th></tr></thead><tbody>$(String(take!(candidate_attack_summary_table)))</tbody></table></div>
        <p><a href="inputs/$(prefix)_candidate_household_attack_rates.csv">Download candidate-level rates and counts CSV</a></p>"""
    end
    screen_dark_summary = IOBuffer()
    for horizon in sort!(unique(row.horizon for row in screen_dark_rows))
        candidates = filter(row -> row.horizon == horizon, screen_dark_rows)
        ratios = [row.ratio for row in candidates]
        recent_ratios = Float64[
            row.recent_ratio for row in candidates if row.recent_ratio !== nothing
        ]
        recent_text = isempty(recent_ratios) ? "Not recorded" :
            @sprintf("%.4f", median(recent_ratios))
        println(screen_dark_summary,
            "<tr><td>Day $horizon</td><td>$(length(candidates))</td>" *
            "<td>$(@sprintf("%.4f", median(ratios)))</td><td>$recent_text</td></tr>")
    end
    screen_dark_section = if isempty(screen_dark_rows)
        "<p>No saved screening dark-figure evaluations were found.</p>"
    else
        """<div class="table-wrap"><table><thead><tr><th>Horizon</th><th>Evaluations</th>
        <th>Median overall ratio</th><th>Median recent ratio</th></tr></thead>
        <tbody>$(String(take!(screen_dark_summary)))</tbody></table></div>"""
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
                    "Charts include completed saved outputs only. SLURM candidate groups use the " *
                    "median score of completed replicates. Dark figure is infection episodes " *
                    "divided by detections, with a 2.5–4.0 target; the displayed trajectory is the " *
                    "replicate closest to that median.</p>")
        println(io, "<div class=\"table-wrap\"><table><thead><tr>" *
                    "<th>Horizon</th><th>Completed outputs</th><th>Best objective</th>" *
                    "<th>Data score</th><th>Temporal penalty</th><th>Overall dark figure</th>" *
                    "<th>Recent dark figure</th>" *
                    "<th>Dark-figure status</th><th>Stage status</th>" *
                    "</tr></thead><tbody>")
        write(io, String(take!(table_rows)))
        println(io, "</tbody></table></div>")
        println(io, "<p><a href=\"partial_candidate_summary.csv\">Candidate summary CSV</a> · " *
                    "<a href=\"inputs/$(prefix)_candidate_scores.csv\">Candidate scores CSV</a></p></section>")
        println(io, graph_section)
        println(io, "<section><h2>Screening dark-figure statistics</h2>")
        println(io, "<p>Summary of saved evaluations under the sibling <code>screen/</code> directory. " *
                    "The CSV has one row per evaluation, including its recent ratio and source path. " *
                    "<a href=\"inputs/$(prefix)_screen_dark_figure.csv\">Download values CSV</a>.</p>")
        println(io, screen_dark_section, "</section>")
        println(io, "<section><h2>Household attack rate</h2>")
        println(io, candidate_attack_section)
        println(io, "<h3>Additional saved screening/grid metrics</h3>")
        println(io, "<p>These are separate saved screening/grid values; they are not inferred from household-attributed daily infections. " *
                    "<a href=\"inputs/$(prefix)_household_attack_rates.csv\">Download values CSV</a>.</p>")
        println(io, attack_section, "</section>")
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
    isempty(horizons) && error(
        "No candidates found in $run_dir. Expected day_<horizon>_seed_* directories or " *
        "SLURM output under fit/slurm_day_<horizon>_round_*/candidate_*; for a fit run, " *
        "set --run-dir to its fit/ directory.",
    )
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
    attack_rate_rows = saved_household_attack_rates(run_dir)
    candidate_attack_rows = candidate_household_attack_rates(run_dir)
    candidate_attack_summary = summarize_candidate_household_attack_rates(candidate_attack_rows)
    screen_dark_rows = saved_screen_dark_figures(run_dir)
    write_screen_dark_figure_csv(
        joinpath(inputs_dir, "$(prefix)_screen_dark_figure.csv"),
        screen_dark_rows,
    )
    write_household_attack_rates_csv(
        joinpath(inputs_dir, "$(prefix)_household_attack_rates.csv"),
        attack_rate_rows,
    )
    write_candidate_household_attack_rates_csv(
        joinpath(inputs_dir, "$(prefix)_candidate_household_attack_rates.csv"),
        candidate_attack_rows,
    )
    candidate_attack_chart = if isempty(candidate_attack_summary)
        nothing
    else
        chart_path = joinpath(inputs_dir, "$(prefix)_candidate_household_attack_rates.svg")
        write_candidate_household_attack_rate_svg(chart_path, candidate_attack_summary)
        "inputs/$(prefix)_candidate_household_attack_rates.svg"
    end
    strain_rows = isempty(stable_horizons) ? NamedTuple[] :
        selected_strain_statistics(selected, stable_horizons)
    write_strain_statistics_csv(
        joinpath(inputs_dir, "$(prefix)_strain_statistics.csv"), strain_rows,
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
        stable_horizons, prefix, latest_checkpoint;
        attack_rate_rows, candidate_attack_summary,
        candidate_attack_chart, screen_dark_rows, include_png=include_png,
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
