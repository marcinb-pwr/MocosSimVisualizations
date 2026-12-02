using Test
using JLD2

include(joinpath(@__DIR__, "..", "scripts", "visualize_run.jl"))

function write_gt_fixture(gt_dir)
    mkpath(gt_dir)
    gt_series = Dict(
        "daily_detections" => [10, 20, -1, 40],
        "daily_deaths" => [0, 1, 0, 1],
        "daily_hospitalizations" => [3, 4, 5, 6],
    )
    for (index, (age_key, _)) in enumerate(AGE_BANDS)
        gt_series["daily_age_$(age_key)_detections"] = [index, index + 1, index + 2, index + 3]
        gt_series["daily_age_$(age_key)_deaths"] = [0, 1, 0, 1]
    end
    for (key, values) in gt_series
        filename = key * ".csv"
        header = key == "daily_hospitalizations" ? "day,7T_Hospitalisierung_Faelle" : "day,value"
        open(joinpath(gt_dir, filename), "w") do io
            println(io, header)
            for (day, value) in enumerate(values)
                println(io, "$day,$value")
            end
        end
    end
    gt_series
end

@testset "Trajectory visualization" begin
    mktempdir() do dir
        gt_dir = joinpath(dir, "gt")
        expected_gt = write_gt_fixture(gt_dir)
        ground_truth = read_ground_truth_data(gt_dir)
        @test ground_truth["daily_detections"] == Float64.(expected_gt["daily_detections"])
        @test ground_truth["daily_hospitalizations"] == Float64.(expected_gt["daily_hospitalizations"])

        output_path = joinpath(dir, "output_daily.jld2")
        jldopen(output_path, "w") do file
            group = JLD2.Group(file, "1")
            for key in ("daily_infections", "daily_detections", "daily_deaths", "daily_hospitalizations")
                group[key] = [1, 2, 3]
            end
            for (index, (age_key, _)) in enumerate(AGE_BANDS)
                group["daily_age_$(age_key)_detections"] = [index, 0, 0]
                group["daily_age_$(age_key)_deaths"] = [0, index, 0]
            end
            for (key, _, _) in CONTACT_SERIES
                group["daily_$(key)"] = key == "householdcontact" ? [1, 0, 2] : [0, 0, 0]
            end
        end

        series = read_trajectory(output_path, 1)
        @test length(series["daily_age_00_04_detections"]) == 3
        @test sum(series["daily_householdcontact"]) == 3
        @test calendar_date(1) == "2020-09-02"
        @test calendar_date(3) == "2020-09-04"
        @test trailing_mean([1.0, 2, 3, 4, 5, 6, 7, 8]) == [1.0, 1.5, 2, 2.5, 3, 3.5, 4, 5]
        @test parse_arguments([output_path, "--gt-dir", gt_dir]).gt_dir == gt_dir
        @test parse_arguments([output_path]).gt_dir == DEFAULT_GT_DIR

        svg = joinpath(dir, "dashboard.svg")
        stats = draw_dashboard(svg, series, "fixture", 1; ground_truth=ground_truth)
        @test stats.household_infections == 3
        @test stats.infections == 6
        @test stats.household_share == 0.5
        @test occursin("Household counts are model-attributed infection events", read(svg, String))
        @test occursin("Detections by age group (7-day average)", read(svg, String))
        @test occursin("Ages 0–4", read(svg, String))
        @test occursin("2020-09-02", read(svg, String))
        @test occursin("Cumulative epidemic outcomes", read(svg, String))
        @test occursin("plot-hit-area", read(svg, String))
        @test occursin("GT detections", read(svg, String))
        @test occursin("GT Ages 0–4", read(svg, String))
        @test occursin("stroke-dasharray=\"7 4\"", read(svg, String))
        @test occursin("-1.0000", read(svg, String))
        figures = figure_definitions(series; ground_truth=ground_truth)
        @test length(figures) == 5
        @test any(line -> line.label == "GT detections" && length(line.values) == 3, figures[1][3])
        @test any(line -> line.label == "GT Ages 0–4", figures[2][3])

        html = joinpath(dir, "dashboard.html")
        write_interactive_html(html, svg, [joinpath(dir, "dashboard.png")])
        html_text = read(html, String)
        @test occursin("wheel", html_text)
        @test occursin("drag to pan", html_text)
        @test occursin("2020-09-02", html_text)

        daily = joinpath(dir, "daily.csv")
        summary = joinpath(dir, "summary.csv")
        write_daily_csv(daily, series; ground_truth=ground_truth)
        write_summary_csv(summary, stats, "fixture", 1)
        @test length(readlines(daily)) == 4
        header = split(readlines(daily)[1], ",")
        daily_values = split(readlines(daily)[2], ",")
        @test header[1:2] == ["simulation_day", "date"]
        @test "gt_daily_detections" in header
        @test "gt_daily_age_00_04_detections" in header
        @test daily_values[1:2] == ["1", "2020-09-02"]
        @test length(daily_values) == length(header)
        @test all(value -> tryparse(Int, value) !== nothing, daily_values[3:end])
        @test daily_values[findfirst(==("gt_daily_detections"), header)] == "10"
        short_daily = joinpath(dir, "short_gt_daily.csv")
        write_daily_csv(short_daily, series; ground_truth=Dict("daily_detections" => [10.0]))
        short_rows = readlines(short_daily)
        @test split(short_rows[3], ",")[findfirst(==("gt_daily_detections"), split(short_rows[1], ","))] == ""
        @test occursin("household_attributed_infections_approx", read(summary, String))
        @test occursin("start_date,2020-09-02", read(summary, String))
    end
end
