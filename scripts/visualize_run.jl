using JLD2
using Printf
using Dates

const SIMULATION_START_DATE = Date(2020, 9, 2)
const ROLLING_WINDOW = 7
const DEFAULT_GT_DIR = normpath(joinpath(@__DIR__, "..", "gt"))

const AGE_BANDS = [
    ("00_04", "Ages 0–4"),
    ("05_14", "Ages 5–14"),
    ("15_34", "Ages 15–34"),
    ("35_59", "Ages 35–59"),
    ("60_79", "Ages 60–79"),
    ("80_plus", "Ages 80+"),
]

const AGE_COLORS = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b"]
const EVENT_COLORS = ["#147d92", "#e19a28", "#ba4a4a", "#7357a6"]
const VARIANT_COLORS = ["#2b6cb0", "#d97706", "#25855a", "#b83252", "#7654a3", "#07838f"]
const CONTACT_SERIES = [
    ("householdcontact", "Household (approx.)", "#c65d2e"),
    ("schoolcontact", "School", "#167d9a"),
    ("classcontact", "Class", "#5a8f29"),
    ("agecouplingcontact", "Age-coupled", "#7357a6"),
    ("constantkernelcontact", "Other kernel", "#b08b32"),
    ("hospitalcontact", "Hospital", "#aa547b"),
    ("outsidecontact", "Outside", "#607d8b"),
]

function usage()
    println("""
    Usage:
      julia --project=. scripts/visualize_run.jl RUN_DIR [--output-dir DIR] [--trajectory-id N] [--gt-dir DIR] [--exclude-variants] [--no-png]
      julia --project=. scripts/visualize_run.jl OUTPUT_DAILY.jld2 [--output-dir DIR] [--trajectory-id N] [--gt-dir DIR] [--exclude-variants] [--no-png]

    RUN_DIR must contain output_daily.jld2. Ground-truth overlays are loaded
    from the project's gt/ directory by default.
    """)
end

function read_ground_truth_file(path)
    isfile(path) || error("Ground-truth file not found: $path")
    lines = readlines(path)
    length(lines) >= 2 || error("Ground-truth file has no data rows: $path")
    header = strip.(split(first(lines), ","))
    length(header) == 2 && header[1] == "day" ||
        error("Expected a day,value-style ground-truth CSV: $path")

    values = Float64[]
    expected_day = 1
    for (line_number, line) in enumerate(lines[2:end])
        isempty(strip(line)) && continue
        cells = strip.(split(line, ","))
        length(cells) == 2 || error("Malformed row $(line_number+1) in $path")
        day = tryparse(Int, cells[1])
        day == expected_day || error("Expected day $expected_day at row $(line_number+1) in $path")
        value = tryparse(Float64, cells[2])
        value !== nothing && isfinite(value) ||
            error("Invalid ground-truth value at row $(line_number+1) in $path")
        push!(values, value)
        expected_day += 1
    end
    isempty(values) && error("Ground-truth file has no data rows: $path")
    values
end

function read_ground_truth_data(gt_dir)
    isdir(gt_dir) || error("Ground-truth directory not found: $gt_dir")
    ground_truth = Dict{String,Vector{Float64}}()
    for (key, filename) in (
        ("daily_detections", "daily_detections.csv"),
        ("daily_deaths", "daily_deaths.csv"),
        ("daily_hospitalizations", "daily_hospitalizations.csv"),
    )
        # Match the scorer and refresh_run_report even in standalone dashboards.
        total = joinpath(gt_dir, replace(filename, "daily_" => "daily_age_total_"))
        path = key != "daily_hospitalizations" && isfile(total) ? total : joinpath(gt_dir, filename)
        ground_truth[key] = read_ground_truth_file(path)
    end
    for (age_key, _) in AGE_BANDS
        for event in ("detections", "deaths")
            key = "daily_age_$(age_key)_$(event)"
            ground_truth[key] = read_ground_truth_file(joinpath(gt_dir, key * ".csv"))
        end
    end
    ground_truth
end

function parse_arguments(args)
    isempty(args) && (usage(); error("A run directory or output_daily.jld2 file is required"))
    input = abspath(args[1])
    output_dir = nothing
    gt_dir = DEFAULT_GT_DIR
    trajectory_id = 1
    include_variants = true
    include_png = true
    i = 2
    while i <= length(args)
        if args[i] == "--output-dir" && i < length(args)
            output_dir = abspath(args[i + 1])
            i += 2
        elseif args[i] == "--trajectory-id" && i < length(args)
            trajectory_id = parse(Int, args[i + 1])
            trajectory_id > 0 || error("--trajectory-id must be a positive integer")
            i += 2
        elseif args[i] == "--exclude-variants"
            include_variants = false
            i += 1
        elseif args[i] == "--no-png"
            include_png = false
            i += 1
        elseif args[i] == "--gt-dir" && i < length(args)
            gt_dir = abspath(args[i + 1])
            i += 2
        else
            usage()
            error("Unknown or incomplete argument: $(args[i])")
        end
    end

    input_file = isdir(input) ? joinpath(input, "output_daily.jld2") : input
    isfile(input_file) || error("Could not find trajectory output: $input_file")
    isdir(gt_dir) || error("Ground-truth directory not found: $gt_dir")
    run_name = isdir(input) ? basename(input) : basename(dirname(input))
    output_dir === nothing && (output_dir = joinpath(dirname(input_file), "visualizations"))
    (input_file=input_file, output_dir=output_dir, trajectory_id=trajectory_id,
     run_name=run_name, gt_dir=gt_dir, include_variants=include_variants,
     include_png=include_png)
end

function required_series(group, key)
    haskey(group, key) || error("Trajectory is missing required output '$key'")
    values = group[key]
    values isa AbstractVector || error("Expected '$key' to be a daily vector")
    result = Float64.(values)
    all(isfinite, result) || error("Output '$key' contains non-finite counts")
    result
end

function load_variant_series!(series, group)
    for key in keys(group)
        name = String(key)
        startswith(name, "daily_variant_") || continue
        series[name] = required_series(group, name)
    end
    series
end

function read_trajectory(path, trajectory_id; include_variants=true)
    jldopen(path, "r") do file
        trajectory_key = string(trajectory_id)
        haskey(file, trajectory_key) || error("Trajectory '$trajectory_key' not found in $path")
        group = file[trajectory_key]

        series = Dict{String,Vector{Float64}}()
        for key in ("daily_infections", "daily_detections", "daily_deaths", "daily_hospitalizations")
            series[key] = required_series(group, key)
        end
        episodes = haskey(group, "daily_first_infections") || haskey(group, "daily_reinfections")
        if episodes
            for key in ("daily_first_infections", "daily_reinfections")
                series[key] = required_series(group, key)
            end
            series["daily_first_infections"] + series["daily_reinfections"] == series["daily_infections"] ||
                error("Inconsistent daily episode counts in $path")
        end
        for (age_key, _) in AGE_BANDS
            for event in ("detections", "deaths")
                key = "daily_age_$(age_key)_$(event)"
                series[key] = required_series(group, key)
            end
        end
        for (contact_key, _) in CONTACT_SERIES
            key = "daily_$(contact_key)"
            haskey(group, key) && (series[key] = required_series(group, key))
        end
        include_variants && load_variant_series!(series, group)
        haskey(series, "daily_householdcontact") ||
            error("Trajectory is missing 'daily_householdcontact'; household attribution cannot be read")

        variant_path = joinpath(dirname(path), "strain_daily.jld2")
        # A previous exporter may have left an unrelated sidecar in the directory.
        # An episode report contains its authoritative breakdowns in the trajectory.
        if include_variants && !episodes && isfile(variant_path)
            jldopen(variant_path, "r") do variant_file
                haskey(variant_file, trajectory_key) ||
                    error("Strain output is missing trajectory '$trajectory_key' in $variant_path")
                load_variant_series!(series, variant_file[trajectory_key])
            end
        end

        lengths = length.(values(series))
        all(==(first(lengths)), lengths) ||
            error("Daily series have inconsistent lengths in trajectory '$trajectory_key'")
        if episodes && include_variants
            for event in ("infections", "reinfections", "detections", "deaths")
                variant_keys = variant_series_keys(series, event)
                !isempty(variant_keys) && sum(series[k] for k in variant_keys) == series["daily_$event"] ||
                    error("Variant counts do not match daily_$event in $path")
            end
        end
        series
    end
end

xml_escape(text) = replace(string(text), "&" => "&amp;", "<" => "&lt;", ">" => "&gt;", "\"" => "&quot;", "'" => "&apos;")

calendar_date(day::Integer) = Dates.format(SIMULATION_START_DATE + Day(day - 1), dateformat"yyyy-mm-dd")

function trailing_mean(values, window=ROLLING_WINDOW)
    [sum(@view values[max(1, day-window+1):day]) / min(window, day) for day in eachindex(values)]
end

function chart_lines(series, keys, labels, colors; smooth=false)
    [(label=labels[index], color=colors[index],
      values=smooth ? trailing_mean(series[keys[index]]) : series[keys[index]],
      dash="")
     for index in eachindex(keys)]
end

function draw_panel(io, x0, y0, width, height, title, lines;
                    y_label="Events per day", panel_id="chart")
    isempty(lines) && error("Cannot render an empty chart: $title")
    left = x0 + 58
    right = x0 + width - 18
    legend_rows = length(lines) > 4 ? cld(length(lines), 4) : 1
    top = y0 + max(74, 62 + 16 * (legend_rows - 1))
    bottom = y0 + height - 42
    plot_width = right - left
    plot_height = bottom - top
    days = length(first(lines).values)
    min_value = min(0.0, minimum(minimum(line.values) for line in lines))
    max_value = max(1.0, maximum(maximum(line.values) for line in lines))
    value_range = max_value - min_value
    series_payload = join(
        (join((line.label, line.color, join((@sprintf("%.4f", value) for value in line.values), ",")), "~")
         for line in lines), "|")

    println(io, """<g class="chart-panel" id="$(xml_escape(panel_id))">""")
    println(io, """<rect x="$x0" y="$y0" width="$width" height="$height" rx="9" fill="#fff" stroke="#dce3e7"/>""")
    println(io, """<text x="$(x0+18)" y="$(y0+28)" class="panel-title">$(xml_escape(title))</text>""")

    legend_x = x0 + 18
    legend_y = y0 + 51
    for (index, line) in enumerate(lines)
        if length(lines) > 4
            column = mod(index - 1, 4)
            row = div(index - 1, 4)
            lx = legend_x + column * 128
            ly = legend_y + row * 16
        else
            lx = legend_x + (index - 1) * min(145, (width - 36) / max(1, length(lines)))
            ly = legend_y
        end
        label = xml_escape(line.label)
        println(io, """<line class="legend-toggle" data-series-label="$label" role="button" tabindex="0" aria-pressed="true" x1="$lx" y1="$(ly-4)" x2="$(lx+15)" y2="$(ly-4)" stroke="$(line.color)" stroke-width="2.5" stroke-dasharray="$(line.dash)"/>""")
        println(io, """<text class="legend legend-toggle" data-series-label="$label" role="button" tabindex="0" aria-pressed="true" x="$(lx+20)" y="$ly">$(label)</text>""")
    end

    for fraction in 0:0.25:1
        value = min_value + value_range * fraction
        py = bottom - plot_height * fraction
        tick_label = value_range < 10 ? @sprintf("%.1f", value) : string(round(Int, value))
        println(io, """<line x1="$left" y1="$py" x2="$right" y2="$py" class="grid"/>""")
        println(io, """<text x="$(left-9)" y="$(py+4)" class="tick" text-anchor="end">$tick_label</text>""")
    end
    println(io, """<line x1="$left" y1="$top" x2="$left" y2="$bottom" class="axis"/>""")
    println(io, """<line x1="$left" y1="$bottom" x2="$right" y2="$bottom" class="axis"/>""")
    for day in unique(round.(Int, range(1, days; length=min(5, days))))
        px = left + (day - 1) / max(days - 1, 1) * plot_width
        println(io, """<text x="$px" y="$(bottom+20)" class="tick" text-anchor="middle">$(calendar_date(day))</text>""")
    end

    for line in lines
        points = String[]
        for (index, value) in enumerate(line.values)
            px = left + (index - 1) / max(days - 1, 1) * plot_width
            py = bottom - (value - min_value) / value_range * plot_height
            push!(points, "$(round(px; digits=2)),$(round(py; digits=2))")
        end
        label = xml_escape(line.label)
        println(io, """<polyline class="series-line" data-series-label="$label" points="$(join(points, " "))" fill="none" stroke="$(line.color)" stroke-width="1.7" stroke-dasharray="$(line.dash)" stroke-linejoin="round" stroke-linecap="round"><title>$(label)</title></polyline>""")
    end
    println(io, """<rect class="plot-hit-area" data-series="$(xml_escape(series_payload))" data-x="$left" data-y="$top" data-width="$plot_width" data-height="$plot_height" data-days="$days" data-crosshair="$(xml_escape(panel_id))-crosshair" x="$left" y="$top" width="$plot_width" height="$plot_height" fill="transparent"/>""")
    println(io, """<line id="$(xml_escape(panel_id))-crosshair" class="crosshair" x1="$left" x2="$left" y1="$top" y2="$bottom" visibility="hidden" pointer-events="none"/>""")
    println(io, """<text x="$(left+plot_width/2)" y="$(y0+height-9)" class="tick" text-anchor="middle">Calendar date</text>""")
    println(io, """<text x="$(x0+14)" y="$(top+plot_height/2)" class="tick" text-anchor="middle" transform="rotate(-90 $(x0+14) $(top+plot_height/2))">$(xml_escape(y_label))</text>""")
    println(io, """</g>""")
end

function cumulative_lines(series)
    cumulative_lines(series, Dict{String,Vector{Float64}}())
end

function cumulative_lines(series, ground_truth)
    keys = ["daily_infections", "daily_detections", "daily_deaths", "daily_hospitalizations"]
    labels = ["Infections", "Detections", "Deaths", "Hospitalizations"]
    lines = NamedTuple[]
    days = length(series["daily_infections"])
    for index in eachindex(keys)
        key = keys[index]
        push!(lines, (label=labels[index], color=EVENT_COLORS[index],
                      values=cumsum(series[key]), dash=""))
        if index > 1 && haskey(ground_truth, key)
            values = ground_truth[key][1:min(days, length(ground_truth[key]))]
            push!(lines, (label="GT " * lowercase(labels[index]), color=EVENT_COLORS[index],
                          values=cumsum(values), dash="7 4"))
        end
    end
    lines
end

function ground_truth_line(ground_truth, key, label, color, days; smooth=false)
    haskey(ground_truth, key) || return nothing
    values = ground_truth[key][1:min(days, length(ground_truth[key]))]
    smooth && (values = trailing_mean(values))
    (label="GT " * label, color=color, values=values, dash="7 4")
end

function event_lines(series, ground_truth, days; smooth=false)
    keys = ["daily_infections", "daily_detections", "daily_deaths", "daily_hospitalizations"]
    labels = ["Infections", "Detections", "Deaths", "Hospitalizations"]
    base = chart_lines(series, keys, labels, EVENT_COLORS; smooth=smooth)
    lines = eltype(base)[]
    for index in eachindex(keys)
        push!(lines, base[index])
        if index > 1
            line = ground_truth_line(ground_truth, keys[index], lowercase(labels[index]),
                                     EVENT_COLORS[index], days; smooth=smooth)
            line === nothing || push!(lines, line)
        end
    end
    lines
end

function age_group_lines(series, ground_truth, event, days; smooth=true)
    lines = NamedTuple[]
    for (index, (age_key, age_label)) in enumerate(AGE_BANDS)
        key = "daily_age_$(age_key)_$(event)"
        values = series[key]
        smooth && (values = trailing_mean(values))
        push!(lines, (label=age_label, color=AGE_COLORS[index], values=values, dash=""))
        line = ground_truth_line(ground_truth, key, age_label, AGE_COLORS[index],
                                 days; smooth=smooth)
        line === nothing || push!(lines, line)
    end
    lines
end

function variant_series_keys(series, event)
    prefix = "daily_variant_$(event)_"
    sort!([key for key in keys(series) if startswith(key, prefix)])
end

function variant_lines(series, event; smooth=true)
    keys = variant_series_keys(series, event)
    [
        (label=uppercasefirst(replace(key, "daily_variant_$(event)_" => "")),
         color=VARIANT_COLORS[mod1(index, length(VARIANT_COLORS))],
         values=smooth ? trailing_mean(series[key]) : series[key],
         dash="")
        for (index, key) in enumerate(keys)
    ]
end

function strain_statistics(series, days)
    by_strain = Dict{String,Dict{String,Float64}}()
    for key in keys(series)
        match_result = match(r"^daily_variant_(detections|deaths)_(.+)$", key)
        match_result === nothing && continue
        measure, strain = match_result.captures
        values = series[key]
        stop = min(days, length(values))
        total = stop == 0 ? 0.0 : sum(@view values[1:stop])
        get!(by_strain, strain, Dict{String,Float64}())[measure] = total
    end
    [
        (
            strain=strain,
            detections=get(totals, "detections", 0.0),
            deaths=get(totals, "deaths", 0.0),
        )
        for (strain, totals) in sort!(collect(by_strain); by=first)
    ]
end

function draw_strain_summary(io, x, y, width, height, rows)
    println(io, """<rect x="$x" y="$y" width="$width" height="$height" rx="8" fill="#fff" stroke="#dce3e7"/>""")
    println(io, """<text x="$(x+18)" y="$(y+30)" class="panel-title">Cumulative detections and deaths by strain</text>""")
    println(io, """<text x="$(x+18)" y="$(y+66)" class="metric-label">Strain</text>""")
    println(io, """<text x="$(x+260)" y="$(y+66)" text-anchor="end" class="metric-label">Detections</text>""")
    println(io, """<text x="$(x+width-18)" y="$(y+66)" text-anchor="end" class="metric-label">Deaths</text>""")
    for (index, row) in enumerate(rows)
        row_y = y + 104 + 42 * (index - 1)
        println(io, """<text x="$(x+18)" y="$row_y" class="legend">$(xml_escape(uppercasefirst(row.strain)))</text>""")
        println(io, """<text x="$(x+260)" y="$row_y" text-anchor="end" class="legend">$(round(Int, row.detections))</text>""")
        println(io, """<text x="$(x+width-18)" y="$row_y" text-anchor="end" class="legend">$(round(Int, row.deaths))</text>""")
    end
    if isempty(rows)
        println(io, """<text x="$(x+18)" y="$(y+104)" class="legend">No strain totals recorded</text>""")
    end
end

function dashboard_style()
    """text{font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif;fill:#263238}.title{font-size:27px;font-weight:700}.subtitle{font-size:14px;fill:#5d6970}.metric{font-size:22px;font-weight:700}.metric-label{font-size:12px;fill:#5d6970}.panel-title{font-size:16px;font-weight:650}.legend{font-size:11px}.tick{font-size:11px;fill:#5d6970}.grid{stroke:#e5e9ec;stroke-width:1}.axis{stroke:#667781;stroke-width:1}.legend-toggle{cursor:pointer}.crosshair{stroke:#34495e;stroke-width:1;stroke-dasharray:4 4}.plot-hit-area{cursor:crosshair}"""
end

function draw_dashboard(path, series, run_name, trajectory_id;
                        ground_truth=Dict{String,Vector{Float64}}())
    days = length(series["daily_infections"])
    total_infections = round(Int, sum(series["daily_infections"]))
    episodes = haskey(series, "daily_first_infections")
    total_detections = round(Int, sum(series["daily_detections"]))
    total_deaths = round(Int, sum(series["daily_deaths"]))
    household = round(Int, sum(series["daily_householdcontact"]))
    household_share = total_infections == 0 ? 0.0 : household / total_infections
    start_date, end_date = calendar_date(1), calendar_date(days)

    strain_stats = strain_statistics(series, days)
    variant_detection_lines = variant_lines(series, "detections")
    variant_death_lines = variant_lines(series, "deaths")
    has_variant_data = !isempty(strain_stats)
    width, height = 1280, has_variant_data ? 1870 : 1470
    open(path, "w") do io
        println(io, """<svg xmlns="http://www.w3.org/2000/svg" class="dashboard-svg" data-start-date="$(start_date)" width="$width" height="$height" viewBox="0 0 $width $height">""")
        println(io, """<rect width="100%" height="100%" fill="#f5f7f8"/>""")
        println(io, """<style>$(dashboard_style())</style>""")
        println(io, """<text x="40" y="38" class="title">Trajectory outcome: $(xml_escape(run_name))</text>""")
        println(io, """<text x="40" y="62" class="subtitle">Trajectory $trajectory_id · $days days · dates $start_date to $end_date (start assumed: 2020-09-02)</text>""")
        println(io, """<text x="40" y="82" class="subtitle">Age groups match RKI bands: ages 0–4, 5–14, 15–34, 35–59, 60–79, and 80+ · Dashed lines show GT</text>""")

        metrics = [
            (episodes ? "Infection episodes" : "Infections", total_infections),
            ("Detections", total_detections),
            ("Deaths", total_deaths),
            ("Household-attributed infections*", household),
        ]
        for (index, (label, value)) in enumerate(metrics)
            x = 40 + (index - 1) * 300
            println(io, """<rect x="$x" y="96" width="278" height="66" rx="8" fill="#fff" stroke="#dce3e7"/>""")
            println(io, """<text x="$(x+16)" y="125" class="metric">$(value)</text>""")
            println(io, """<text x="$(x+16)" y="147" class="metric-label">$(xml_escape(label))</text>""")
        end
        println(io, """<text x="40" y="181" class="subtitle">* Household counts are model-attributed infection events, not unique infected households or an attack rate.</text>""")
        println(io, """<text x="40" y="198" class="subtitle">$(household) / $(total_infections) infections ($( @sprintf("%.1f", household_share * 100))%) attributed to households; this estimate is approximate and may be biased.</text>""")

        events = event_lines(series, ground_truth, days)
        draw_panel(io, 40, 210, 585, 380, "Daily epidemic outcomes",
            events; panel_id="daily-outcomes")
        for (plot_index, event) in enumerate(("detections", "deaths"))
            x, y = plot_index == 1 ? (655, 210) : (40, 610)
            age_lines = age_group_lines(series, ground_truth, event, days)
            title = event == "detections" ? "Detections by age group (7-day average)" : "Deaths by age group (7-day average)"
            draw_panel(io, x, y, 585, 380, title, age_lines; panel_id="age-$event")
        end

        contact_lines = [
            (label=label, color=color, values=trailing_mean(series["daily_$(key)"]), dash="")
            for (key, label, color) in CONTACT_SERIES if haskey(series, "daily_$(key)")
        ]
        draw_panel(io, 655, 610, 585, 380, "Infections by contact setting (7-day average)",
            contact_lines; y_label="Attributed infections", panel_id="contact-setting")
        if has_variant_data
            isempty(variant_detection_lines) ||
                draw_panel(io, 40, 1010, 585, 380, "Detections by strain (7-day average)",
                    variant_detection_lines; panel_id="strain-detections")
            isempty(variant_death_lines) ||
                draw_panel(io, 655, 1010, 585, 380, "Deaths by strain (7-day average)",
                    variant_death_lines; panel_id="strain-deaths")
        end
        cumulative_y = has_variant_data ? 1410 : 1010
        if has_variant_data
            draw_panel(io, 40, cumulative_y, 760, 380, "Cumulative epidemic outcomes",
                cumulative_lines(series, ground_truth); y_label="Cumulative events", panel_id="cumulative-outcomes")
            draw_strain_summary(io, 820, cumulative_y, 420, 380, strain_stats)
        else
            draw_panel(io, 40, cumulative_y, 1200, 380, "Cumulative epidemic outcomes",
                cumulative_lines(series, ground_truth); y_label="Cumulative events", panel_id="cumulative-outcomes")
        end
        note = "Contact setting is the simulator's transmission-tree attribution; household estimates are approximate and potentially biased."
        has_variant_data && (note *= " Strain panels have no strain-specific ground truth.")
        println(io, """<text x="40" y="$(height-40)" class="subtitle">$(note)</text>""")
        println(io, """</svg>""")
    end
    (infections=total_infections, detections=total_detections, deaths=total_deaths,
     first_infections=episodes ? round(Int, sum(series["daily_first_infections"])) : nothing,
     reinfections=episodes ? round(Int, sum(series["daily_reinfections"])) : nothing,
     household_infections=household, household_share=household_share, days=days,
     start_date=start_date, end_date=end_date, strain_statistics=strain_stats)
end

function figure_definitions(series; ground_truth=Dict{String,Vector{Float64}}())
    days = length(series["daily_infections"])
    daily_lines = event_lines(series, ground_truth, days; smooth=true)
    detection_lines = age_group_lines(series, ground_truth, "detections", days)
    death_lines = age_group_lines(series, ground_truth, "deaths", days)
    contact_lines = [
        (label=label, color=color, values=trailing_mean(series["daily_$(key)"]), dash="")
        for (key, label, color) in CONTACT_SERIES if haskey(series, "daily_$(key)")
    ]
    figures = [
        ("daily_epidemic_outcomes", "Daily epidemic outcomes (7-day average)", daily_lines, "Events per day"),
        ("age_group_detections", "Detections by age group (7-day average)", detection_lines, "Detections per day"),
        ("age_group_deaths", "Deaths by age group (7-day average)", death_lines, "Deaths per day"),
        ("contact_setting_infections", "Infections by attributed contact setting (7-day average)", contact_lines, "Attributed infections per day"),
    ]
    variant_detections = variant_lines(series, "detections")
    variant_deaths = variant_lines(series, "deaths")
    isempty(variant_detections) ||
        push!(figures, ("strain_detections", "Detections by strain (7-day average)", variant_detections, "Detections per day"))
    isempty(variant_deaths) ||
        push!(figures, ("strain_deaths", "Deaths by strain (7-day average)", variant_deaths, "Deaths per day"))
    push!(figures, ("cumulative_outcomes", "Cumulative epidemic outcomes",
                    cumulative_lines(series, ground_truth), "Cumulative events"))
    figures
end

function write_figure_svg(path, title, lines, y_label, panel_id)
    width, height = 1600, 900
    open(path, "w") do io
        println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="$width" height="$height" viewBox="0 0 $width $height">""")
        println(io, """<rect width="100%" height="100%" fill="#f5f7f8"/>""")
        println(io, """<style>$(dashboard_style())</style>""")
        draw_panel(io, 20, 20, 1560, 850, title, lines; y_label=y_label, panel_id=panel_id)
        println(io, """<text x="25" y="892" class="subtitle">Calendar dates assume a simulation start of 2020-09-02. Daily charts use a trailing 7-day average.</text>""")
        println(io, """</svg>""")
    end
end

function write_pngs(svg_paths)
    converter = Sys.which("rsvg-convert")
    converter === nothing && error("PNG export requires 'rsvg-convert' (librsvg). SVG and HTML files were written.")
    png_paths = String[]
    for svg_path in svg_paths
        png_path = replace(svg_path, r"\.svg$" => ".png")
        run(`$converter -o $png_path $svg_path`)
        isfile(png_path) && filesize(png_path) > 0 || error("PNG conversion failed for $svg_path")
        push!(png_paths, png_path)
    end
    png_paths
end

const INTERACTIVE_SCRIPT = raw"""
(() => {
  const svg = document.querySelector(".dashboard-svg");
  const tooltip = document.getElementById("tooltip");
  const view = svg.viewBox.baseVal;
  const home = {x: view.x, y: view.y, width: view.width, height: view.height};
  let drag = null;

  function pointInSvg(event) {
    const point = svg.createSVGPoint();
    point.x = event.clientX;
    point.y = event.clientY;
    return point.matrixTransform(svg.getScreenCTM().inverse());
  }

  function dateForDay(day) {
    const date = new Date(svg.dataset.startDate + "T00:00:00Z");
    date.setUTCDate(date.getUTCDate() + day - 1);
    return date.toISOString().slice(0, 10);
  }

  function showValues(hit, event) {
    if (drag) return;
    const point = pointInSvg(event);
    const left = Number(hit.dataset.x);
    const width = Number(hit.dataset.width);
    const days = Number(hit.dataset.days);
    const fraction = Math.max(0, Math.min(1, (point.x - left) / width));
    const day = Math.max(1, Math.min(days, Math.round(1 + fraction * (days - 1))));
    const chart = hit.closest(".chart-panel");
    const rows = hit.dataset.series.split("|").map(entry => {
      const [label, color, packed] = entry.split("~");
      const line = [...chart.querySelectorAll(".series-line")]
        .find(node => node.dataset.seriesLabel === label);
      if (line && line.style.display === "none") return null;
      const value = Number(packed.split(",")[day - 1]);
      return value === undefined || Number.isNaN(value)
        ? null
        : `${label}: ${value.toLocaleString(undefined, {maximumFractionDigits: 1})}`;
    }).filter(Boolean);
    const crosshair = document.getElementById(hit.dataset.crosshair);
    const x = left + fraction * width;
    crosshair.setAttribute("x1", x);
    crosshair.setAttribute("x2", x);
    crosshair.setAttribute("visibility", "visible");
    tooltip.textContent = [`${dateForDay(day)} (day ${day})`, ...rows].join("\n");
    tooltip.style.display = "block";
    tooltip.style.left = `${Math.min(event.clientX + 12, window.innerWidth - 330)}px`;
    tooltip.style.top = `${Math.min(event.clientY + 12, window.innerHeight - 180)}px`;
  }

  document.querySelectorAll(".plot-hit-area").forEach(hit => {
    hit.addEventListener("pointermove", event => showValues(hit, event));
    hit.addEventListener("pointerleave", () => {
      document.getElementById(hit.dataset.crosshair).setAttribute("visibility", "hidden");
      tooltip.style.display = "none";
    });
  });

  document.querySelectorAll(".legend-toggle").forEach(toggle => {
    const activate = () => {
      const chart = toggle.closest(".chart-panel");
      const label = toggle.dataset.seriesLabel;
      const line = [...chart.querySelectorAll(".series-line")]
        .find(node => node.dataset.seriesLabel === label);
      const hide = line.style.display !== "none";
      chart.querySelectorAll(".series-line").forEach(node => {
        if (node.dataset.seriesLabel === label) node.style.display = hide ? "none" : "";
      });
      chart.querySelectorAll(".legend-toggle").forEach(node => {
        if (node.dataset.seriesLabel === label) {
          node.classList.toggle("disabled", hide);
          node.setAttribute("aria-pressed", String(!hide));
        }
      });
    };
    toggle.addEventListener("click", activate);
    toggle.addEventListener("keydown", event => {
      if (event.key === "Enter" || event.key === " ") {
        event.preventDefault();
        activate();
      }
    });
  });

  function zoomAt(point, factor) {
    const width = Math.max(home.width * 0.15, Math.min(home.width, view.width * factor));
    const height = width * home.height / home.width;
    const rx = (point.x - view.x) / view.width;
    const ry = (point.y - view.y) / view.height;
    view.x = point.x - rx * width;
    view.y = point.y - ry * height;
    view.width = width;
    view.height = height;
    view.x = Math.max(home.x, Math.min(home.x + home.width - width, view.x));
    view.y = Math.max(home.y, Math.min(home.y + home.height - height, view.y));
  }

  svg.addEventListener("wheel", event => {
    event.preventDefault();
    zoomAt(pointInSvg(event), event.deltaY < 0 ? 0.85 : 1.18);
  }, {passive: false});

  svg.addEventListener("pointerdown", event => {
    if (event.button !== 0 || event.target.closest(".legend-toggle")) return;
    drag = {
      clientX: event.clientX, clientY: event.clientY,
      x: view.x, y: view.y,
      scaleX: view.width / svg.getBoundingClientRect().width,
      scaleY: view.height / svg.getBoundingClientRect().height
    };
    svg.setPointerCapture(event.pointerId);
    svg.classList.add("dragging");
  });
  svg.addEventListener("pointermove", event => {
    if (!drag) return;
    view.x = Math.max(home.x, Math.min(home.x + home.width - view.width,
      drag.x - (event.clientX - drag.clientX) * drag.scaleX));
    view.y = Math.max(home.y, Math.min(home.y + home.height - view.height,
      drag.y - (event.clientY - drag.clientY) * drag.scaleY));
  });
  const stopDrag = () => { drag = null; svg.classList.remove("dragging"); };
  svg.addEventListener("pointerup", stopDrag);
  svg.addEventListener("pointercancel", stopDrag);

  document.querySelectorAll("[data-zoom]").forEach(button => {
    button.addEventListener("click", () => {
      const factor = Number(button.dataset.zoom);
      if (factor === 0) {
        view.x = home.x; view.y = home.y;
        view.width = home.width; view.height = home.height;
      } else {
        zoomAt({x: view.x + view.width / 2, y: view.y + view.height / 2}, factor);
      }
    });
  });
})();
"""

function write_interactive_html(path, svg_path, png_paths; analysis_reports=NamedTuple[])
    svg_content = read(svg_path, String)
    open(path, "w") do io
        println(io, """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Interactive trajectory dashboard</title>
<style>
body{font-family:Arial,sans-serif;background:#f5f7f8;color:#263238;margin:24px}
.card{background:#fff;border:1px solid #dce3e7;border-radius:10px;padding:16px;margin:16px 0}
.toolbar{display:flex;align-items:center;gap:10px;flex-wrap:wrap}
button,a{font:inherit;padding:7px 11px;border:1px solid #c8d0dc;border-radius:6px;background:#fff;color:#263238;text-decoration:none;cursor:pointer}
.hint{color:#5d6970;font-size:13px;margin-left:8px}
.dashboard-svg{display:block;width:100%;height:auto;touch-action:none;cursor:grab}
.dashboard-svg.dragging{cursor:grabbing}
.legend-toggle:hover{text-decoration:underline}
.legend-toggle.disabled{opacity:.3}
.report-grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(400px,1fr));gap:14px}
.report-card{min-width:0;border:1px solid #dce3e7;border-radius:8px;padding:12px}
.report-card h3{font-size:16px;margin:0 0 10px}
.report-card img{display:block;width:100%;height:auto}
.report-links{margin-top:8px;color:#5d6970}
@media(max-width:600px){.report-grid{grid-template-columns:1fr}}
#tooltip{display:none;position:fixed;z-index:5;pointer-events:none;white-space:pre;background:#172033;color:#fff;padding:9px 11px;border-radius:6px;font:12px/1.45 ui-monospace,monospace;box-shadow:0 2px 8px #17203333}
</style>
</head>
<body>
<h1>Interactive trajectory dashboard</h1>
<div class="card toolbar">
  <button data-zoom="0.8" aria-label="Zoom in">Zoom in</button>
  <button data-zoom="1.25" aria-label="Zoom out">Zoom out</button>
  <button data-zoom="0" aria-label="Reset zoom">Reset view</button>
  <span class="hint">Hover over a chart for date/value annotations. Scroll to zoom, drag to pan, and click a legend label to show or hide a line.</span>
</div>
<div class="card">""")
        print(io, svg_content)
        println(io, """</div>
""")
        write_run_analysis_section(io, path, analysis_reports)
        if !isempty(png_paths)
            println(io, """<div class="card toolbar"><strong>PNG figures:</strong>""")
            for png_path in png_paths
                name = basename(png_path)
                println(io, """<a href="$(xml_escape(name))" download="$(xml_escape(name))">$(xml_escape(name))</a>""")
            end
            println(io, "</div>")
        end
        println(io, """<div id="tooltip" role="status"></div>
<script>
$(INTERACTIVE_SCRIPT)
</script>
</body>
</html>""")
    end
end

function is_run_report_png(filename)
    endswith(filename, "_fitness_by_horizon.png") ||
    endswith(filename, "_score_evolution.png") ||
    occursin(r"_best_[0-9]+(?:_[0-9]+)*_vs_gt\.png$", filename)
end

function is_run_report_svg(filename)
    endswith(filename, "_fitness_by_horizon.svg") ||
    endswith(filename, "_score_evolution.svg") ||
    occursin(r"_best_[0-9]+(?:_[0-9]+)*_vs_gt\.svg$", filename)
end

function run_report_title(filename)
    stem = splitext(filename)[1]
    if endswith(stem, "_fitness_by_horizon")
        return "Candidate fitness by horizon"
    elseif endswith(stem, "_score_evolution")
        return "Optimization score evolution"
    end
    horizons = match(r"_best_([0-9]+(?:_[0-9]+)*)_vs_gt$", stem)
    horizons === nothing && return stem
    "Best runs at horizons $(replace(horizons.captures[1], "_" => ", ")) days vs ground truth"
end

function find_run_analysis_reports(input_file; include_png=true)
    input_dir = dirname(input_file)
    candidates = unique([input_dir, dirname(input_dir)])
    for directory in candidates
        isdir(directory) || continue
        images = sort(filter(include_png ? is_run_report_png : is_run_report_svg,
                             readdir(directory)))
        isempty(images) && continue
        reports = NamedTuple[]
        for image in images
            stem = splitext(image)[1]
            svg_path = joinpath(directory, stem * ".svg")
            png_path = joinpath(directory, stem * ".png")
            csv_name = endswith(stem, "_vs_gt") ? stem * "_daily.csv" : stem * ".csv"
            csv_path = joinpath(directory, csv_name)
            push!(reports, (
                title=run_report_title(image),
                image_path=joinpath(directory, image),
                image_format=uppercase(splitext(image)[2][2:end]),
                png_path=isfile(png_path) ? png_path : nothing,
                svg_path=isfile(svg_path) ? svg_path : nothing,
                csv_path=isfile(csv_path) ? csv_path : nothing,
            ))
        end
        return reports
    end
    NamedTuple[]
end

function relative_html_path(target_path, html_path)
    replace(relpath(target_path, dirname(html_path)), "\\" => "/")
end

function write_run_analysis_section(io, html_path, reports)
    isempty(reports) && return
    println(io, """<section class="card"><h2>Run analysis reports</h2><div class="report-grid">""")
    for report in reports
        image_href = xml_escape(relative_html_path(report.image_path, html_path))
        println(io, """<article class="report-card"><h3>$(xml_escape(report.title))</h3>""")
        println(io, """<a href="$image_href" target="_blank" rel="noopener"><img src="$image_href" alt="$(xml_escape(report.title))"></a>""")
        print(io, """<nav class="report-links"><a href="$image_href" target="_blank" rel="noopener">$(report.image_format)</a>""")
        if report.svg_path !== nothing && report.image_format != "SVG"
            svg_href = xml_escape(relative_html_path(report.svg_path, html_path))
            print(io, """ · <a href="$svg_href" target="_blank" rel="noopener">SVG</a>""")
        end
        if report.csv_path !== nothing
            csv_href = xml_escape(relative_html_path(report.csv_path, html_path))
            print(io, """ · <a href="$csv_href" download>CSV data</a>""")
        end
        println(io, "</nav></article>")
    end
    println(io, "</div></section>")
end

csv_escape(value) = "\"" * replace(string(value), "\"" => "\"\"") * "\""

function write_daily_csv(path, series; ground_truth=Dict{String,Vector{Float64}}())
    days = length(series["daily_infections"])
    age_columns = ["daily_age_$(band[1])_$(event)" for event in ("detections", "deaths") for band in AGE_BANDS]
    contact_columns = ["daily_$(key)" for (key, _, _) in CONTACT_SERIES if haskey(series, "daily_$(key)")]
    variant_columns = sort!([key for key in keys(series) if startswith(key, "daily_variant_")])
    episode_columns = [key for key in ("daily_first_infections", "daily_reinfections") if haskey(series, key)]
    value_columns = vcat(
        ["daily_infections", "daily_detections", "daily_deaths", "daily_hospitalizations"],
        age_columns, contact_columns, variant_columns, episode_columns)
    gt_keys = vcat(
        ["daily_detections", "daily_deaths", "daily_hospitalizations"],
        ["daily_age_$(age_key)_$(event)" for event in ("detections", "deaths") for (age_key, _) in AGE_BANDS])
    filter!(key -> haskey(ground_truth, key), gt_keys)
    columns = vcat(["simulation_day", "date"], value_columns, ["gt_$(key)" for key in gt_keys])
    open(path, "w") do io
        println(io, join(columns, ","))
        for day in 1:days
            row = [string(day), calendar_date(day)]
            append!(row, (string(round(Int, series[key][day])) for key in value_columns))
            append!(row, (day <= length(ground_truth[key]) ?
                          string(round(Int, ground_truth[key][day])) : "" for key in gt_keys))
            println(io, join(row, ","))
        end
    end
end

function write_summary_csv(path, stats, run_name, trajectory_id)
    open(path, "w") do io
        println(io, "run,trajectory_id,metric,value,definition")
        rows = [
            ("days", stats.days, "Number of daily observations"),
            ("start_date", stats.start_date, "Assumed calendar date for simulation day 1"),
            ("end_date", stats.end_date, "Calendar date for the final simulation day"),
            ("infections", stats.infections, isnothing(stats.first_infections) ?
             "Total infections" : "All infection episodes including reinfections"),
            ("detections", stats.detections, "Total detections"),
            ("deaths", stats.deaths, "Total deaths"),
            ("household_attributed_infections_approx", stats.household_infections,
             "Transmission events classified as household contact; approximate, potentially biased, not unique households"),
            ("household_share_of_infections_approx", @sprintf("%.6f", stats.household_share),
             "Household-attributed transmission events divided by all infections; approximate, potentially biased"),
        ]
        if !isnothing(stats.first_infections)
            push!(rows, ("first_infections", stats.first_infections, "People infected at least once"))
            push!(rows, ("reinfections", stats.reinfections, "Infection episodes after the first infection per person"))
        end
        for strain in stats.strain_statistics
            push!(rows, (
                "strain_$(strain.strain)_detections", round(Int, strain.detections),
                "Cumulative detections attributed to $(strain.strain)",
            ))
            push!(rows, (
                "strain_$(strain.strain)_deaths", round(Int, strain.deaths),
                "Cumulative deaths attributed to $(strain.strain)",
            ))
        end
        for (metric, value, definition) in rows
            println(io, join((csv_escape(run_name), trajectory_id, metric, value, csv_escape(definition)), ","))
        end
    end
end

function main(args)
    options = parse_arguments(args)
    series = read_trajectory(options.input_file, options.trajectory_id;
                             include_variants=options.include_variants)
    ground_truth = read_ground_truth_data(options.gt_dir)
    mkpath(options.output_dir)
    dashboard_svg = joinpath(options.output_dir, "trajectory_dashboard.svg")
    dashboard_html = joinpath(options.output_dir, "trajectory_dashboard.html")
    daily_csv = joinpath(options.output_dir, "daily_trajectory.csv")
    summary_csv = joinpath(options.output_dir, "trajectory_summary.csv")
    stats = draw_dashboard(dashboard_svg, series, options.run_name, options.trajectory_id;
                           ground_truth=ground_truth)
    svg_paths = [dashboard_svg]
    for (name, title, lines, y_label) in figure_definitions(series; ground_truth=ground_truth)
        figure_svg = joinpath(options.output_dir, name * ".svg")
        write_figure_svg(figure_svg, title, lines, y_label, replace(name, "_" => "-"))
        push!(svg_paths, figure_svg)
    end
    png_paths = options.include_png ? write_pngs(svg_paths) : String[]
    analysis_reports = find_run_analysis_reports(
        options.input_file; include_png=options.include_png,
    )
    write_interactive_html(dashboard_html, dashboard_svg, png_paths;
                           analysis_reports=analysis_reports)
    write_daily_csv(daily_csv, series; ground_truth=ground_truth)
    write_summary_csv(summary_csv, stats, options.run_name, options.trajectory_id)
    println("Interactive dashboard: $dashboard_html")
    println("Static dashboard: $dashboard_svg")
    for png_path in png_paths
        println("PNG: $png_path")
    end
    println("Daily data: $daily_csv")
    println("Summary: $summary_csv")
    println("Ground truth: $(options.gt_dir)")
    println("Run analysis reports: $(length(analysis_reports))")
    println("Household-attributed infections (approx.): $(stats.household_infections) / $(stats.infections) ($( @sprintf("%.1f", stats.household_share * 100))%)")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
