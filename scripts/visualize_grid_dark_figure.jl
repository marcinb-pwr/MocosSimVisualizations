module GridDarkFigureVisualization

using JSON
using JLD2
using Printf

const DARK_FIGURE_BAND = (2.0, 4.0)
const DARK_FIGURE_COLORS = ((49, 130, 189), (253, 174, 97), (215, 25, 28))

function dark_figure_usage()
    println(stderr, "Usage: julia --project=. scripts/visualize_grid_dark_figure.jl GRID_RESULT.json [--output-dir DIR]")
end

function parse_dark_figure_arguments(args)
    isempty(args) && (dark_figure_usage(); error("A grid_result.json file or grid run directory is required"))
    input = abspath(args[1])
    output_dir = nothing
    i = 2
    while i <= length(args)
        if args[i] == "--output-dir" && i < length(args)
            output_dir = abspath(args[i + 1])
            i += 2
        else
            dark_figure_usage()
            error("Unknown or incomplete argument: $(args[i])")
        end
    end
    grid_result = isdir(input) ? joinpath(input, "grid_result.json") : input
    isfile(grid_result) || error("Could not find grid result: $grid_result")
    output_dir === nothing && (output_dir = joinpath(dirname(grid_result), "dark_figure_visualization"))
    (; grid_result, output_dir)
end

dark_xml_escape(value) = replace(string(value), "&" => "&amp;", "<" => "&lt;",
                                 ">" => "&gt;", "\"" => "&quot;", "'" => "&apos;")

dark_csv_escape(value) = "\"" * replace(string(value), "\"" => "\"\"") * "\""

function json_get(object, key, default=nothing)
    object isa AbstractDict ? get(object, key, default) : default
end

function finite_number(value, description)
    value isa Real && isfinite(value) || error("$description must be a finite number")
    Float64(value)
end

function daily_counts(values, horizon, description)
    values isa AbstractVector && length(values) == horizon ||
        error("$description must contain exactly $horizon daily counts")
    counts = Int[]
    for value in values
        value isa Real && isfinite(value) && value >= 0 && isinteger(value) ||
            error("$description must contain nonnegative integer counts")
        push!(counts, Int(value))
    end
    counts
end

function candidate_infection_episodes(metrics, candidate_dir, horizon)
    for key in ("daily_infection_episodes", "infection_episodes", "daily_infections", "infections_by_day")
        haskey(metrics, key) && return daily_counts(metrics[key], horizon, "grid_metrics.$key")
    end

    trajectory_path = joinpath(candidate_dir, "output_daily.jld2")
    isfile(trajectory_path) || error(
        "No daily infection episodes in grid_metrics.json and no output_daily.jld2 in $candidate_dir")
    jldopen(trajectory_path, "r") do file
        haskey(file, "1") || error("Trajectory '1' is missing from $trajectory_path")
        group = file["1"]
        haskey(group, "daily_infections") ||
            error("daily_infections is missing from $trajectory_path")
        values = group["daily_infections"]
        values isa AbstractVector && length(values) >= horizon ||
            error("daily_infections in $trajectory_path does not cover horizon $horizon")
        daily_counts(values[1:horizon], horizon, "output_daily.jld2 daily_infections")
    end
end

function load_grid_evaluation(row, grid_result_path, horizon, band)
    metrics = json_get(row, "metrics")
    metrics isa AbstractDict || return nothing
    config_value = json_get(row, "config_path")
    config_value isa AbstractString || return nothing
    config_path = isabspath(config_value) ? config_value :
                  normpath(joinpath(dirname(grid_result_path), config_value))
    isfile(config_path) || error("Candidate config not found: $config_path")
    candidate_dir = dirname(config_path)
    metrics_path = joinpath(candidate_dir, "grid_metrics.json")
    isfile(metrics_path) || error("Candidate grid metrics not found: $metrics_path")
    raw = JSON.parsefile(metrics_path)
    raw_horizon = json_get(raw, "horizon")
    raw_horizon == horizon || error("$metrics_path has horizon $raw_horizon, expected $horizon")

    infections_total = json_get(raw, "infections")
    infections_total isa Real && isfinite(infections_total) && infections_total >= 0 &&
        isinteger(infections_total) || error("Invalid infection total in $metrics_path")
    infections = candidate_infection_episodes(raw, candidate_dir, horizon)
    sum(infections) == infections_total ||
        error("Daily infection episodes in $candidate_dir sum to $(sum(infections)), but grid_metrics.json reports $infections_total")

    detections = daily_counts(json_get(raw, "detections"), horizon, "grid_metrics.detections")
    deaths = daily_counts(json_get(raw, "deaths"), horizon, "grid_metrics.deaths")
    total_detections, total_deaths = sum(detections), sum(deaths)
    cumulative = json_get(metrics, "cumulative", Dict{String,Any}())
    report_detections = json_get(cumulative, "detections")
    report_deaths = json_get(cumulative, "deaths")
    report_detections === nothing || report_detections == total_detections ||
        error("Reported cumulative detections do not match $metrics_path")
    report_deaths === nothing || report_deaths == total_deaths ||
        error("Reported cumulative deaths do not match $metrics_path")

    expected_ratio = total_detections > 0 ? infections_total / total_detections : nothing
    reported_ratio = json_get(metrics, "dark_figure")
    if reported_ratio !== nothing
        reported_ratio = finite_number(reported_ratio, "metrics.dark_figure")
        expected_ratio === nothing && error("dark_figure is reported despite zero detections")
        isapprox(reported_ratio, expected_ratio; rtol=1e-8, atol=1e-10) ||
            error("Reported dark figure $reported_ratio does not match infection/detection totals $expected_ratio")
    end
    ratio = reported_ratio === nothing ? expected_ratio : reported_ratio
    if ratio !== nothing
        ratio = Float64(ratio)
    end

    values = json_get(row, "values", Dict{String,Any}())
    mild_probability = json_get(values, "mild_detection_prob")
    age_coupling = json_get(values, "age_coupling_param")
    mild_probability === nothing && error("Evaluation is missing mild_detection_prob")
    age_coupling === nothing && error("Evaluation is missing age_coupling_param")
    mild_probability = finite_number(mild_probability, "mild_detection_prob")
    age_coupling = finite_number(age_coupling, "age_coupling_param")
    attack_rate = json_get(metrics, "attack_rate")
    attack_rate === nothing || (attack_rate = finite_number(attack_rate, "metrics.attack_rate"))
    score = json_get(row, "score")
    score === nothing || (score = finite_number(score, "evaluation.score"))
    run_name = basename(candidate_dir)
    round_number = json_get(row, "round", 0)
    round_number isa Integer || (round_number = 0)
    evaluation_id = "$(round_number)-$(run_name)"
    in_band = json_get(metrics, "dark_figure_in_band")
    in_band === nothing && (in_band = ratio !== nothing && band[1] <= ratio <= band[2])

    cumulative_ratios = Vector{Union{Nothing,Float64}}(undef, horizon)
    trailing_ratios = similar(cumulative_ratios)
    for day in 1:horizon
        cumulative_detections = sum(@view detections[1:day])
        trailing_start = max(1, day - 6)
        trailing_detections = sum(@view detections[trailing_start:day])
        cumulative_ratios[day] = cumulative_detections == 0 ? nothing :
            sum(@view infections[1:day]) / cumulative_detections
        trailing_ratios[day] = trailing_detections == 0 ? nothing :
            sum(@view infections[trailing_start:day]) / trailing_detections
    end

    (; evaluation_id, run_name, config_path, horizon, infections, detections, deaths,
       infection_total=Int(infections_total), detection_total=total_detections,
       death_total=total_deaths, mild_probability, age_coupling, dark_figure=ratio,
       in_band=Bool(in_band), attack_rate, score, round=Int(round_number),
       cumulative_ratios, trailing_ratios)
end

function read_grid_evaluations(grid_result_path)
    report = JSON.parsefile(grid_result_path)
    horizon = json_get(report, "horizon")
    horizon isa Integer && horizon > 0 || error("grid_result.json has no valid horizon")
    band_value = json_get(report, "dark_figure_band", collect(DARK_FIGURE_BAND))
    band_value isa AbstractVector && length(band_value) == 2 ||
        error("dark_figure_band must contain lower and upper bounds")
    band = (finite_number(band_value[1], "dark_figure_band lower bound"),
            finite_number(band_value[2], "dark_figure_band upper bound"))
    band[1] < band[2] || error("dark_figure_band lower bound must be below its upper bound")
    raw_evaluations = json_get(report, "evaluations")
    raw_evaluations isa AbstractVector || error("grid_result.json has no evaluations array")
    evaluations = NamedTuple[]
    skipped = 0
    for row in raw_evaluations
        result = load_grid_evaluation(row, grid_result_path, Int(horizon), band)
        result === nothing ? (skipped += 1) : push!(evaluations, result)
    end
    isempty(evaluations) && error("No complete grid evaluations with readable metrics in $grid_result_path")
    sort!(evaluations; by=row -> (row.round, row.run_name))
    evaluations, Int(horizon), band, skipped
end

function dark_color(value, minimum_value, maximum_value)
    t = maximum_value == minimum_value ? 0.5 :
        clamp((value - minimum_value) / (maximum_value - minimum_value), 0.0, 1.0)
    segment = t <= 0.5 ? 1 : 2
    local_t = t <= 0.5 ? 2t : 2(t - 0.5)
    first_color, second_color = DARK_FIGURE_COLORS[segment], DARK_FIGURE_COLORS[segment + 1]
    channels = ntuple(index -> round(Int, first_color[index] * (1 - local_t) +
                                     second_color[index] * local_t), 3)
    "#" * join(string(channel, base=16, pad=2) for channel in channels)
end

function nice_tick(value)
    abs(value) < 10 ? @sprintf("%.2f", value) : @sprintf("%.1f", value)
end

function plot_bounds(values, band)
    low = min(minimum(values), band[1])
    high = max(maximum(values), band[2])
    padding = max((high - low) * 0.08, 0.05)
    low - padding, high + padding
end

function draw_dark_figure_scatter(path, evaluations, band)
    points = filter(row -> row.dark_figure !== nothing, evaluations)
    isempty(points) && error("No evaluations have a defined dark figure to plot")
    width, height = 1120, 700
    left, right, top, bottom = 105.0, 150.0, 92.0, 105.0
    plot_width, plot_height = width - left - right, height - top - bottom
    x_values = getproperty.(points, :mild_probability)
    y_values = getproperty.(points, :dark_figure)
    x_min, x_max = extrema(x_values)
    x_padding = x_max == x_min ? max(abs(x_min) * 0.05, 0.05) : (x_max - x_min) * 0.06
    x_min, x_max = x_min - x_padding, x_max + x_padding
    y_min, y_max = plot_bounds(y_values, band)
    x(value) = left + (value - x_min) / (x_max - x_min) * plot_width
    y(value) = top + (y_max - value) / (y_max - y_min) * plot_height
    age_values = getproperty.(points, :age_coupling)
    age_min, age_max = extrema(age_values)

    open(path, "w") do io
        println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="$width" height="$height" viewBox="0 0 $width $height">""")
        println(io, """<rect width="100%" height="100%" fill="#fff"/>""")
        println(io, """<style>text{font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif;fill:#263238}.title{font-size:25px;font-weight:700}.subtitle{font-size:14px;fill:#5d6970}.axis{font-size:13px}.tick{font-size:12px}.grid{stroke:#e5e9ec;stroke-width:1}.point{stroke:#fff;stroke-width:1;fill-opacity:.84}</style>""")
        println(io, """<defs><linearGradient id="age-scale" x1="0" x2="0" y1="1" y2="0">""")
        println(io, """<stop offset="0%" stop-color="$(dark_color(age_min, age_min, age_max))"/><stop offset="50%" stop-color="$(dark_color((age_min+age_max)/2, age_min, age_max))"/><stop offset="100%" stop-color="$(dark_color(age_max, age_min, age_max))"/></linearGradient></defs>""")
        println(io, """<text x="$left" y="37" class="title">Dark figure by candidate parameters</text>""")
        println(io, """<text x="$left" y="61" class="subtitle">Total infection episodes ÷ detections over 0 ≤ t &lt; H · reference band $(nice_tick(band[1]))–$(nice_tick(band[2]))</text>""")
        band_y, band_height = y(band[2]), y(band[1]) - y(band[2])
        println(io, """<rect x="$left" y="$band_y" width="$plot_width" height="$band_height" fill="#77b985" fill-opacity=".17"/>""")
        println(io, """<text x="$(left+8)" y="$(band_y+18)" class="subtitle">warmup band</text>""")
        for fraction in 0:0.2:1
            value = y_min + (y_max - y_min) * fraction
            py = y(value)
            println(io, """<line x1="$left" y1="$py" x2="$(left+plot_width)" y2="$py" class="grid"/>""")
            println(io, """<text x="$(left-10)" y="$(py+4)" class="tick" text-anchor="end">$(nice_tick(value))</text>""")
        end
        for fraction in 0:0.25:1
            value = x_min + (x_max - x_min) * fraction
            px = x(value)
            println(io, """<line x1="$px" y1="$top" x2="$px" y2="$(top+plot_height)" class="grid"/>""")
            println(io, """<text x="$px" y="$(top+plot_height+22)" class="tick" text-anchor="middle">$(nice_tick(value))</text>""")
        end
        println(io, """<line x1="$left" y1="$top" x2="$left" y2="$(top+plot_height)" stroke="#50616b"/>""")
        println(io, """<line x1="$left" y1="$(top+plot_height)" x2="$(left+plot_width)" y2="$(top+plot_height)" stroke="#50616b"/>""")
        println(io, """<text x="$(left+plot_width/2)" y="$(height-28)" class="axis" text-anchor="middle">mild_detection_prob</text>""")
        println(io, """<text x="25" y="$(top+plot_height/2)" class="axis" text-anchor="middle" transform="rotate(-90 25 $(top+plot_height/2))">Dark figure (infection episodes / detection)</text>""")
        for row in points
            attack = row.attack_rate === nothing ? "not available" : @sprintf("%.4f", row.attack_rate)
            band_status = row.in_band ? "in warmup band" : "outside warmup band"
            tooltip = "$(row.run_name)\nmild_detection_prob=$(nice_tick(row.mild_probability))\nage_coupling_param=$(nice_tick(row.age_coupling))\ndark figure=$(@sprintf("%.4f", row.dark_figure)) ($(band_status))\nattack rate=$(attack)\ndetections=$(row.detection_total)\ndeaths=$(row.death_total)"
            fill = dark_color(row.age_coupling, age_min, age_max)
            println(io, """<circle cx="$(x(row.mild_probability))" cy="$(y(row.dark_figure))" r="5" fill="$fill" class="point"><title>$(dark_xml_escape(tooltip))</title></circle>""")
        end
        legend_x, legend_y = width - 105, top + 35
        println(io, """<rect x="$legend_x" y="$legend_y" width="17" height="200" fill="url(#age-scale)"/>""")
        println(io, """<text x="$(legend_x+25)" y="$(legend_y+5)" class="tick">$(nice_tick(age_max))</text>""")
        println(io, """<text x="$(legend_x+25)" y="$(legend_y+200)" class="tick">$(nice_tick(age_min))</text>""")
        println(io, """<text x="$(legend_x+8)" y="$(legend_y-12)" class="axis" text-anchor="middle">age_coupling</text>""")
        println(io, """<text x="$left" y="$(height-7)" class="subtitle">Hover for attack rate, detections, and deaths. No GT dark figure is shown: GT has no independent infection-total estimate.</text>""")
        println(io, "</svg>")
    end
end

function timeline_range(evaluation, mode)
    ratios = mode == :cumulative ? evaluation.cumulative_ratios : evaluation.trailing_ratios
    valid = filter(!isnothing, ratios)
    isempty(valid) ? plot_bounds(collect(DARK_FIGURE_BAND), DARK_FIGURE_BAND) :
        plot_bounds(Float64.(valid), DARK_FIGURE_BAND)
end

function draw_timeline_svg(path, evaluation, band; mode=:trailing7)
    width, height = 1120, 650
    left, right, top, bottom = 95.0, 45.0, 95.0, 100.0
    plot_width, plot_height = width - left - right, height - top - bottom
    horizon = evaluation.horizon
    x(day) = left + (day - 1) / max(horizon - 1, 1) * plot_width
    ratios = mode == :cumulative ? evaluation.cumulative_ratios : evaluation.trailing_ratios
    y_min, y_max = timeline_range(evaluation, mode)
    y(value) = top + (y_max - value) / (y_max - y_min) * plot_height
    open(path, "w") do io
        println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="$width" height="$height" viewBox="0 0 $width $height">""")
        println(io, """<rect width="100%" height="100%" fill="#fff"/>""")
        println(io, """<style>text{font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif;fill:#263238}.title{font-size:23px;font-weight:700}.subtitle{font-size:13px;fill:#5d6970}.axis{font-size:13px}.tick{font-size:11px}.grid{stroke:#e5e9ec;stroke-width:1}</style>""")
        label = mode == :cumulative ? "Cumulative dark figure" : "Trailing 7-day dark figure"
        println(io, """<text x="$left" y="35" class="title">$(label) · $(dark_xml_escape(evaluation.run_name))</text>""")
        println(io, """<text x="$left" y="58" class="subtitle">Each day d is [d−1,d); infections and detections are dated separately.</text>""")
        band_y, band_height = y(band[2]), y(band[1]) - y(band[2])
        println(io, """<rect x="$left" y="$band_y" width="$plot_width" height="$band_height" fill="#77b985" fill-opacity=".17"/>""")
        for fraction in 0:0.2:1
            value = y_min + (y_max - y_min) * fraction
            py = y(value)
            println(io, """<line x1="$left" y1="$py" x2="$(left+plot_width)" y2="$py" class="grid"/>""")
            println(io, """<text x="$(left-9)" y="$(py+4)" class="tick" text-anchor="end">$(nice_tick(value))</text>""")
        end
        for day in unique(round.(Int, range(1, horizon; length=min(6, horizon))))
            px = x(day)
            println(io, """<line x1="$px" y1="$top" x2="$px" y2="$(top+plot_height)" class="grid"/>""")
            println(io, """<text x="$px" y="$(top+plot_height+22)" class="tick" text-anchor="middle">$day</text>""")
        end
        println(io, """<line x1="$left" y1="$top" x2="$left" y2="$(top+plot_height)" stroke="#50616b"/>""")
        println(io, """<line x1="$left" y1="$(top+plot_height)" x2="$(left+plot_width)" y2="$(top+plot_height)" stroke="#50616b"/>""")
        println(io, """<text x="$(left+plot_width/2)" y="$(height-30)" class="axis" text-anchor="middle">Simulation day (day d covers [d−1,d))</text>""")
        println(io, """<text x="24" y="$(top+plot_height/2)" class="axis" text-anchor="middle" transform="rotate(-90 24 $(top+plot_height/2))">Infection episodes per detection</text>""")
        color = dark_color(evaluation.age_coupling, evaluation.age_coupling, evaluation.age_coupling)
        segment = String[]
        function flush_segment()
            isempty(segment) && return
            println(io, """<polyline points="$(join(segment, " "))" fill="none" stroke="$color" stroke-width="2.5" stroke-linejoin="round" stroke-linecap="round"/>""")
            empty!(segment)
        end
        for (day, value) in enumerate(ratios)
            if value === nothing
                flush_segment()
                continue
            end
            push!(segment, "$(round(x(day); digits=2)),$(round(y(value); digits=2))")
        end
        flush_segment()
        println(io, """<text x="$left" y="$(height-7)" class="subtitle">Gaps indicate a zero detection sum for the selected window. Short-window ratios reflect timing as well as ascertainment.</text>""")
        println(io, "</svg>")
    end
end

function write_grid_candidates_csv(path, evaluations)
    open(path, "w") do io
        println(io, "evaluation_id,run,mild_detection_prob,age_coupling_param,dark_figure,dark_figure_in_band,attack_rate,detections,deaths,score")
        for row in evaluations
            fields = (row.evaluation_id, row.run_name, row.mild_probability, row.age_coupling,
                      row.dark_figure, row.in_band, row.attack_rate, row.detection_total,
                      row.death_total, row.score)
            println(io, join(dark_csv_escape.(something.(fields, "")), ","))
        end
    end
end

function write_dark_figure_timeline_csv(path, evaluations)
    open(path, "w") do io
        println(io, "evaluation_id,run,horizon,simulation_day,time_start,time_end,daily_infection_episodes,daily_detections,cumulative_infections,cumulative_detections,cumulative_dark_figure,trailing_7d_infections,trailing_7d_detections,trailing_7d_dark_figure,mild_detection_prob,age_coupling_param")
        for row in evaluations, day in 1:row.horizon
            cumulative_start = 1
            trailing_start = max(1, day - 6)
            cum_inf = sum(@view row.infections[cumulative_start:day])
            cum_det = sum(@view row.detections[cumulative_start:day])
            trail_inf = sum(@view row.infections[trailing_start:day])
            trail_det = sum(@view row.detections[trailing_start:day])
            values = (row.evaluation_id, row.run_name, row.horizon, day, day-1, day,
                      row.infections[day], row.detections[day], cum_inf, cum_det,
                      row.cumulative_ratios[day], trail_inf, trail_det,
                      row.trailing_ratios[day], row.mild_probability, row.age_coupling)
            println(io, join(dark_csv_escape.(something.(values, "")), ","))
        end
    end
end

function js_json(value)
    replace(JSON.json(value), "<" => "\\u003c", ">" => "\\u003e", "&" => "\\u0026")
end

function write_dark_figure_html(path, scatter_svg, evaluations, band, default_index)
    scatter_href = dark_xml_escape(basename(scatter_svg))
    options = [
        (; id=row.evaluation_id, run=row.run_name, horizon=row.horizon,
           mild_detection_prob=row.mild_probability, age_coupling_param=row.age_coupling,
           dark_figure=row.dark_figure, infections=row.infections, detections=row.detections,
           cumulative=row.cumulative_ratios, trailing7=row.trailing_ratios)
        for row in evaluations
    ]
    payload = replace(js_json(options), "</" => "<\\/")
    open(path, "w") do io
        println(io, """<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Grid dark-figure visualization</title>
<style>
body{font:16px/1.5 system-ui,-apple-system,"Segoe UI",sans-serif;margin:24px auto;max-width:1250px;padding:0 16px;background:#f5f7f8;color:#263238}
section{background:#fff;border:1px solid #dce3e7;border-radius:10px;padding:18px;margin:18px 0}
h1,h2{line-height:1.25}.note{background:#fff8e7;border-left:4px solid #e19a28;padding:12px 16px}
img{max-width:100%;height:auto;display:block}.controls{display:flex;gap:14px;align-items:end;flex-wrap:wrap}
label{display:flex;flex-direction:column;gap:4px;font-weight:600}select{font:inherit;padding:7px;border:1px solid #bbc7ce;border-radius:5px}
svg{width:100%;height:auto;display:block}.links{font-size:14px}
@media(max-width:600px){body{margin:10px auto;padding:0 8px}}
</style></head><body>
<h1>Grid dark-figure analysis</h1>
<p class="note">Dark figure = infection episodes ÷ detections over 0 ≤ t &lt; H. Counts include reinfections. The daily series uses events in [d−1,d); infection and detection dates differ, so short-window ratios reflect timing as well as ascertainment. A GT dark figure is not shown because GT has no independent total-infection estimate.</p>
<section><h2>Candidate parameter comparison</h2><p>Each point is colored by <code>age_coupling_param</code>; hover for attack rate, detections, deaths, and band status. The shaded band is the warmup reference range, $(nice_tick(band[1]))–$(nice_tick(band[2])).</p>
<img src="$scatter_href" alt="Dark figure by mild detection probability, colored by age coupling parameter">
<p class="links"><a href="$scatter_href">Open scatter SVG</a> · <a href="dark_figure_candidates.csv" download>Candidate CSV</a></p></section>
<section><h2>Daily dark-figure timeline</h2><div class="controls">
<label>Candidate<select id="candidate-select"></select></label>
<label>Ratio window<select id="window-select"><option value="trailing7">Trailing 7 days</option><option value="cumulative">Cumulative from day 1</option></select></label>
</div><p id="timeline-summary"></p>
<svg id="timeline" viewBox="0 0 1120 650" role="img" aria-label="Daily dark figure timeline"></svg>
<p class="links"><a href="dark_figure_timeline.svg">Static default timeline SVG</a> · <a href="dark_figure_timeline.csv" download>Daily infection and detection counts, all candidates</a></p>
</section>
<script>
const candidates = $payload;
const band = [$(band[1]), $(band[2])];
const select = document.getElementById("candidate-select");
const mode = document.getElementById("window-select");
const svg = document.getElementById("timeline");
const summary = document.getElementById("timeline-summary");
for (const [index, row] of candidates.entries()) {
  const option = document.createElement("option");
  option.value = String(index);
  option.textContent = `\${row.run} · mild=\${row.mild_detection_prob.toFixed(4)} · age=\${row.age_coupling_param.toFixed(4)} · dark=\${row.dark_figure === null ? "n/a" : row.dark_figure.toFixed(3)}`;
  select.append(option);
}
select.value = String($(default_index - 1));
function renderTimeline() {
  const row = candidates[Number(select.value)];
  const values = mode.value === "cumulative" ? row.cumulative : row.trailing7;
  const valid = values.filter(value => value !== null);
  const minValue = Math.min(...band, ...(valid.length ? valid : band));
  const maxValue = Math.max(...band, ...(valid.length ? valid : band));
  const padding = Math.max((maxValue - minValue) * 0.08, 0.05);
  const yMin = minValue - padding, yMax = maxValue + padding;
  const W=1120,H=650,L=95,R=45,T=95,B=100,PW=W-L-R,PH=H-T-B;
  const x = day => L + (day-1)/Math.max(row.horizon-1,1)*PW;
  const y = value => T + (yMax-value)/(yMax-yMin)*PH;
  const ns="http://www.w3.org/2000/svg";
  const el=(tag,attrs={},text="")=>{const n=document.createElementNS(ns,tag);for(const [k,v] of Object.entries(attrs))n.setAttribute(k,v);if(text)n.textContent=text;return n;};
  svg.replaceChildren();
  svg.append(el("rect",{x:L,y:y(band[1]),width:PW,height:y(band[0])-y(band[1]),fill:"#77b985","fill-opacity":".17"}));
  for(let i=0;i<=5;i++){const value=yMin+(yMax-yMin)*i/5,py=y(value);svg.append(el("line",{x1:L,y1:py,x2:L+PW,y2:py,stroke:"#e5e9ec"}));svg.append(el("text",{x:L-9,y:py+4,"text-anchor":"end",fill:"#5d6970","font-size":"11"},value.toFixed(2)));}
  const tickCount=Math.min(6,row.horizon);
  for(let i=0;i<tickCount;i++){const day=Math.round(1+i*(row.horizon-1)/Math.max(tickCount-1,1)),px=x(day);svg.append(el("line",{x1:px,y1:T,x2:px,y2:T+PH,stroke:"#e5e9ec"}));svg.append(el("text",{x:px,y:T+PH+22,"text-anchor":"middle",fill:"#5d6970","font-size":"11"},String(day)));}
  svg.append(el("line",{x1:L,y1:T,x2:L,y2:T+PH,stroke:"#50616b"}),el("line",{x1:L,y1:T+PH,x2:L+PW,y2:T+PH,stroke:"#50616b"}));
  svg.append(el("text",{x:L+PW/2,y:H-30,"text-anchor":"middle",fill:"#263238","font-size":"13"},"Simulation day d ([d−1,d))"));
  svg.append(el("text",{x:24,y:T+PH/2,"text-anchor":"middle",transform:`rotate(-90 24 \${T+PH/2})`,fill:"#263238","font-size":"13"},mode.value==="cumulative"?"Cumulative infection episodes per detection":"Trailing 7-day infection episodes per detection"));
  let segment=[];
  const flush=()=>{if(!segment.length)return;svg.append(el("polyline",{points:segment.join(" "),fill:"none",stroke:"#2878a5","stroke-width":"2.5","stroke-linejoin":"round","stroke-linecap":"round"}));segment=[];};
  values.forEach((value,index)=>{if(value===null){flush();return;}const day=index+1,px=x(day),py=y(value);segment.push(`\${px},\${py}`);const circle=el("circle",{cx:px,cy:py,r:2.5,fill:"#2878a5"});circle.append(el("title",{},`Day \${day} [\${day-1},\${day}): dark figure \${value.toFixed(4)}; infections \${row.infections[index]}, detections \${row.detections[index]}`));svg.append(circle);});
  flush();
  const detected=row.detections.reduce((a,b)=>a+b,0),infected=row.infections.reduce((a,b)=>a+b,0);
  summary.textContent=`\${row.run}: \${infected} infection episodes / \${detected} detections over 0 ≤ t < \${row.horizon}; \${mode.value==="cumulative"?"cumulative from day 1":"ratio of sums in each trailing 7-day window"}. Zero-detection windows appear as gaps.`;
}
select.addEventListener("change",renderTimeline);
mode.addEventListener("change",renderTimeline);
renderTimeline();
</script></body></html>""")
    end
end

function write_dark_figure_png(svg_path)
    converter = Sys.which("rsvg-convert")
    converter === nothing && error("PNG export requires 'rsvg-convert' (librsvg)")
    png_path = replace(svg_path, r"\.svg$" => ".png")
    run(`$converter -o $png_path $svg_path`)
    isfile(png_path) && filesize(png_path) > 0 || error("PNG conversion failed for $svg_path")
    png_path
end

function visualize_grid_dark_figure(grid_result_path, output_dir)
    evaluations, horizon, band, skipped = read_grid_evaluations(grid_result_path)
    mkpath(output_dir)
    scatter_svg = joinpath(output_dir, "dark_figure_by_parameters.svg")
    timeline_svg = joinpath(output_dir, "dark_figure_timeline.svg")
    candidates_csv = joinpath(output_dir, "dark_figure_candidates.csv")
    timeline_csv = joinpath(output_dir, "dark_figure_timeline.csv")
    html_path = joinpath(output_dir, "dark_figure_report.html")

    plot_evaluations = filter(row -> row.dark_figure !== nothing, evaluations)
    draw_dark_figure_scatter(scatter_svg, evaluations, band)
    scores = filter(row -> row.score !== nothing, evaluations)
    default_row = isempty(scores) ? first(evaluations) : first(sort(scores; by=row -> row.score))
    draw_timeline_svg(timeline_svg, default_row, band; mode=:trailing7)
    write_grid_candidates_csv(candidates_csv, evaluations)
    write_dark_figure_timeline_csv(timeline_csv, evaluations)
    write_dark_figure_html(html_path, scatter_svg, evaluations, band,
                           findfirst(row -> row.evaluation_id == default_row.evaluation_id, evaluations))
    scatter_png = write_dark_figure_png(scatter_svg)
    timeline_png = write_dark_figure_png(timeline_svg)
    (; evaluations=length(evaluations), plotted=length(plot_evaluations), skipped,
       scatter_svg, scatter_png, timeline_svg, timeline_png, timeline_csv, candidates_csv, html_path)
end

function main(args)
    options = parse_dark_figure_arguments(args)
    outputs = visualize_grid_dark_figure(options.grid_result, options.output_dir)
    println("Evaluations included: $(outputs.evaluations)")
    println("Evaluations plotted: $(outputs.plotted)")
    println("Incomplete evaluations skipped: $(outputs.skipped)")
    println("Interactive report: $(outputs.html_path)")
    println("Candidate comparison: $(outputs.scatter_svg)")
    println("Candidate comparison PNG: $(outputs.scatter_png)")
    println("Timeline: $(outputs.timeline_svg)")
    println("Timeline PNG: $(outputs.timeline_png)")
    println("Daily timeline CSV: $(outputs.timeline_csv)")
    println("Candidate CSV: $(outputs.candidates_csv)")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end

end
