using Test
using JLD2
using JSON

include(joinpath(@__DIR__, "..", "scripts", "visualize_run.jl"))
include(joinpath(@__DIR__, "..", "scripts", "visualize_grid_dark_figure.jl"))
include(joinpath(@__DIR__, "..", "scripts", "refresh_run_report.jl"))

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

function write_report_trajectory(path)
    jldopen(path, "w") do file
        group = JLD2.Group(file, "1")
        for (key, values) in (
            ("daily_infections", [10, 11, 12]),
            ("daily_detections", [2, 3, 4]),
            ("daily_deaths", [0, 1, 0]),
            ("daily_hospitalizations", [1, 1, 2]),
        )
            group[key] = values
        end
        for (index, (age_key, _)) in enumerate(AGE_BANDS)
            group["daily_age_$(age_key)_detections"] = fill(index, 3)
            group["daily_age_$(age_key)_deaths"] = fill(index - 1, 3)
        end
        for (key, _, _) in CONTACT_SERIES
            group["daily_$(key)"] = fill(1, 3)
        end
        group["daily_variant_detections_chinese"] = [1, 2, 3]
        group["daily_variant_deaths_chinese"] = [0, 1, 0]
    end
end

@testset "Grid dark-figure visualization" begin
    mktempdir() do dir
        horizon = 10
        function write_candidate(run_name, infections, detections, deaths, mild, age;
                                 export_infections_in_metrics=false)
            candidate_dir = joinpath(dir, run_name)
            mkpath(candidate_dir)
            config_path = joinpath(candidate_dir, "config_candidate.json")
            write(config_path, "{}")
            metrics = Dict{String,Any}(
                "horizon" => horizon,
                "infections" => sum(infections),
                "detections" => detections,
                "deaths" => deaths,
            )
            export_infections_in_metrics && (metrics["infection_episodes"] = infections)
            open(joinpath(candidate_dir, "grid_metrics.json"), "w") do io
                JSON.print(io, metrics)
            end
            if !export_infections_in_metrics
                jldopen(joinpath(candidate_dir, "output_daily.jld2"), "w") do file
                    group = JLD2.Group(file, "1")
                    group["daily_infections"] = infections
                end
            end
            detection_total, death_total = sum(detections), sum(deaths)
            ratio = sum(infections) / detection_total
            Dict{String,Any}(
                "round" => 1,
                "values" => Dict("mild_detection_prob" => mild, "age_coupling_param" => age),
                "score" => ratio,
                "config_path" => config_path,
                "metrics" => Dict(
                    "dark_figure" => ratio,
                    "dark_figure_in_band" => 2 <= ratio <= 4,
                    "attack_rate" => 0.25,
                    "cumulative" => Dict("detections" => detection_total, "deaths" => death_total),
                ),
            )
        end

        first_infections = collect(1:horizon)
        first_detections = [1; zeros(Int, horizon - 2); 1]
        first_deaths = [0, 0, 1, 0, 0, 0, 0, 0, 0, 1]
        second_infections = fill(2, horizon)
        second_detections = [0, 0, 2, 0, 0, 0, 0, 0, 0, 0]
        second_deaths = zeros(Int, horizon)
        evaluations = [
            write_candidate("day_10_seed_a", first_infections, first_detections,
                            first_deaths, 0.15, 0.4),
            write_candidate("day_10_seed_b", second_infections, second_detections,
                            second_deaths, 0.25, 0.8; export_infections_in_metrics=true),
        ]
        grid_result = joinpath(dir, "grid_result.json")
        open(grid_result, "w") do io
            JSON.print(io, Dict(
                "horizon" => horizon,
                "dark_figure_band" => [2.0, 4.0],
                "evaluations" => evaluations,
            ))
        end

        rows, parsed_horizon, band, skipped =
            GridDarkFigureVisualization.read_grid_evaluations(grid_result)
        @test parsed_horizon == horizon
        @test band == (2.0, 4.0)
        @test skipped == 0
        @test length(rows) == 2
        first_row = only(filter(row -> row.run_name == "day_10_seed_a", rows))
        second_row = only(filter(row -> row.run_name == "day_10_seed_b", rows))
        @test first_row.dark_figure == 27.5
        @test sum(first_row.infections) == 55
        @test first_row.cumulative_ratios[8] == 36.0
        @test first_row.trailing_ratios[8] === nothing
        @test first_row.trailing_ratios[10] == 49.0
        @test second_row.cumulative_ratios[1] === nothing
        @test second_row.trailing_ratios[2] === nothing
        @test second_row.cumulative_ratios[3] == 3.0

        scatter = joinpath(dir, "dark_figure_by_parameters.svg")
        timeline = joinpath(dir, "dark_figure_timeline.svg")
        candidates_csv = joinpath(dir, "dark_figure_candidates.csv")
        timeline_csv = joinpath(dir, "dark_figure_timeline.csv")
        html = joinpath(dir, "dark_figure_report.html")
        GridDarkFigureVisualization.draw_dark_figure_scatter(scatter, rows, band)
        GridDarkFigureVisualization.draw_timeline_svg(timeline, first_row, band)
        GridDarkFigureVisualization.write_grid_candidates_csv(candidates_csv, rows)
        GridDarkFigureVisualization.write_dark_figure_timeline_csv(timeline_csv, rows)
        GridDarkFigureVisualization.write_dark_figure_html(html, scatter, rows, band, 1)

        scatter_text = read(scatter, String)
        @test occursin("mild_detection_prob", scatter_text)
        @test occursin("age_coupling_param", scatter_text)
        @test occursin("attack rate=0.2500", scatter_text)
        @test occursin("detections=2", scatter_text)
        @test occursin("deaths=2", scatter_text)
        @test occursin("fill-opacity=\".17\"", scatter_text)
        timeline_text = read(timeline, String)
        @test occursin("[d−1,d)", timeline_text)
        @test length(collect(eachmatch(r"<polyline", timeline_text))) == 2

        csv_lines = readlines(timeline_csv)
        header = split(csv_lines[1], ",")
        @test "daily_infection_episodes" in header
        @test "trailing_7d_dark_figure" in header
        run_index = findfirst(==("run"), header)
        day_index = findfirst(==("simulation_day"), header)
        day_eight_rows = filter(csv_lines[2:end]) do line
            fields = split(line, ",")
            strip(fields[run_index], '"') == "day_10_seed_a" &&
                strip(fields[day_index], '"') == "8"
        end
        @test length(day_eight_rows) == 1
        day_eight = only(day_eight_rows)
        day_eight_values = split(day_eight, ",")
        @test day_eight_values[findfirst(==("trailing_7d_dark_figure"), header)] == "\"\""
        @test occursin("Cumulative from day 1", read(html, String))
        @test occursin("Trailing 7 days", read(html, String))
        @test occursin("no independent total-infection estimate", read(html, String))

        generated = GridDarkFigureVisualization.visualize_grid_dark_figure(
            grid_result, joinpath(dir, "generated"))
        @test generated.evaluations == 2
        @test generated.plotted == 2
        @test isfile(generated.html_path)
        @test isfile(generated.timeline_csv)
        for png_path in (generated.scatter_png, generated.timeline_png)
            @test filesize(png_path) > 0
            @test read(png_path, 8) == UInt8[0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a]
        end
    end
end

function write_report_fixture(report_dir)
    names = [
        "boosted_mortality_best_150_180_vs_gt",
        "boosted_mortality_best_150_180_210_vs_gt",
        "boosted_mortality_fitness_by_horizon",
        "boosted_mortality_score_evolution",
    ]
    for name in names
        write(joinpath(report_dir, name * ".png"), "png fixture")
        write(joinpath(report_dir, name * ".svg"), "<svg/>")
        csv_name = endswith(name, "_vs_gt") ? name * "_daily.csv" :
                   endswith(name, "_score_evolution") ? name * ".csv" : nothing
        csv_name === nothing || write(joinpath(report_dir, csv_name), "day,value\n1,1\n")
    end
    write(joinpath(report_dir, "unrelated.png"), "ignore me")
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
        @test isempty(variant_series_keys(series, "detections"))
        @test length(figure_definitions(series; ground_truth=ground_truth)) == 5

        strain_output_path = joinpath(dir, "strain_daily.jld2")
        cp(output_path, strain_output_path)
        jldopen(strain_output_path, "a") do file
            group = file["1"]
            group["daily_variant_detections_chinese"] = [0, 1, 2]
            group["daily_variant_detections_omicron"] = [0, 0, 0]
            group["daily_variant_deaths_chinese"] = [1, 0, 1]
            group["daily_variant_deaths_omicron"] = [0, 0, 0]
        end
        series = read_trajectory(strain_output_path, 1)
        @test variant_series_keys(series, "detections") ==
            ["daily_variant_detections_chinese", "daily_variant_detections_omicron"]
        @test sum(series["daily_variant_detections_chinese"]) == 3
        @test sum(series["daily_variant_deaths_chinese"]) == 2
        excluded_series = read_trajectory(output_path, 1; include_variants=false)
        @test isempty(variant_series_keys(excluded_series, "detections"))
        @test isempty(variant_series_keys(excluded_series, "deaths"))
        @test calendar_date(1) == "2020-09-02"
        @test calendar_date(3) == "2020-09-04"
        @test trailing_mean([1.0, 2, 3, 4, 5, 6, 7, 8]) == [1.0, 1.5, 2, 2.5, 3, 3.5, 4, 5]
        @test parse_arguments([output_path, "--gt-dir", gt_dir]).gt_dir == gt_dir
        @test parse_arguments([output_path]).gt_dir == DEFAULT_GT_DIR
        @test !parse_arguments([output_path, "--exclude-variants"]).include_variants
        @test !parse_arguments([output_path, "--no-png"]).include_png

        svg = joinpath(dir, "dashboard.svg")
        stats = draw_dashboard(svg, series, "fixture", 1; ground_truth=ground_truth)
        @test stats.household_infections == 3
        @test stats.infections == 6
        @test stats.household_share == 0.5
        @test only(filter(row -> row.strain == "chinese", stats.strain_statistics)).detections == 3
        @test only(filter(row -> row.strain == "chinese", stats.strain_statistics)).deaths == 2
        @test occursin("Household counts are model-attributed infection events", read(svg, String))
        @test occursin("Detections by age group (7-day average)", read(svg, String))
        @test occursin("Ages 0–4", read(svg, String))
        @test occursin("2020-09-02", read(svg, String))
        @test occursin("Cumulative epidemic outcomes", read(svg, String))
        @test occursin("plot-hit-area", read(svg, String))
        @test occursin("GT detections", read(svg, String))
        @test occursin("GT Ages 0–4", read(svg, String))
        @test occursin("Detections by strain (7-day average)", read(svg, String))
        @test occursin("Deaths by strain (7-day average)", read(svg, String))
        @test occursin("Cumulative detections and deaths by strain", read(svg, String))
        @test occursin(">Chinese<", read(svg, String))
        @test occursin("Strain panels have no strain-specific ground truth", read(svg, String))
        @test !occursin("GT Omicron", read(svg, String))
        @test occursin("stroke-dasharray=\"7 4\"", read(svg, String))
        @test occursin("-1.0000", read(svg, String))
        figures = figure_definitions(series; ground_truth=ground_truth)
        @test length(figures) == 7
        @test any(line -> line.label == "GT detections" && length(line.values) == 3, figures[1][3])
        @test any(line -> line.label == "GT Ages 0–4", figures[2][3])
        @test figures[5][1] == "strain_detections"
        @test figures[6][1] == "strain_deaths"
        @test [line.label for line in figures[5][3]] == ["Chinese", "Omicron"]

        html = joinpath(dir, "dashboard.html")
        write_interactive_html(html, svg, [joinpath(dir, "dashboard.png")])
        html_text = read(html, String)
        @test occursin("wheel", html_text)
        @test occursin("drag to pan", html_text)
        @test occursin("2020-09-02", html_text)
        @test !occursin("Run analysis reports", html_text)

        write_report_fixture(dir)
        reports = find_run_analysis_reports(output_path)
        @test length(reports) == 4
        @test any(report -> report.title == "Best runs at horizons 150, 180 days vs ground truth", reports)
        @test count(report -> report.csv_path !== nothing, reports) == 3
        report_html_dir = joinpath(dir, "visualizations")
        mkpath(report_html_dir)
        report_html = joinpath(report_html_dir, "dashboard.html")
        report_png = joinpath(report_html_dir, "dashboard.png")
        write(report_png, "png fixture")
        write_interactive_html(report_html, svg, [report_png]; analysis_reports=reports)
        report_html_text = read(report_html, String)
        @test occursin("Run analysis reports", report_html_text)
        @test occursin("../boosted_mortality_best_150_180_vs_gt.png", report_html_text)
        @test occursin("../boosted_mortality_best_150_180_vs_gt.svg", report_html_text)
        @test occursin("../boosted_mortality_best_150_180_vs_gt_daily.csv", report_html_text)
        @test occursin("../boosted_mortality_score_evolution.csv", report_html_text)
        @test !occursin("unrelated.png", report_html_text)
        svg_reports = find_run_analysis_reports(output_path; include_png=false)
        @test length(svg_reports) == 4
        svg_report_html = joinpath(report_html_dir, "svg-reports.html")
        write_interactive_html(svg_report_html, svg, String[];
                               analysis_reports=svg_reports)
        svg_report_text = read(svg_report_html, String)
        @test occursin("../boosted_mortality_best_150_180_vs_gt.svg", svg_report_text)
        @test !occursin("../boosted_mortality_best_150_180_vs_gt.png", svg_report_text)
        @test !occursin("PNG figures:", svg_report_text)

        svg_only_dashboard = joinpath(dir, "svg-only-dashboard")
        main([
            output_path, "--output-dir", svg_only_dashboard,
            "--gt-dir", gt_dir, "--exclude-variants", "--no-png",
        ])
        @test isfile(joinpath(svg_only_dashboard, "trajectory_dashboard.svg"))
        @test isfile(joinpath(svg_only_dashboard, "trajectory_dashboard.html"))
        @test !isfile(joinpath(svg_only_dashboard, "trajectory_dashboard.png"))
        svg_only_html = read(joinpath(svg_only_dashboard, "trajectory_dashboard.html"), String)
        @test occursin("<svg", svg_only_html)
        @test !occursin("PNG figures:", svg_only_html)

        daily = joinpath(dir, "daily.csv")
        summary = joinpath(dir, "summary.csv")
        write_daily_csv(daily, series; ground_truth=ground_truth)
        write_summary_csv(summary, stats, "fixture", 1)
        @test length(readlines(daily)) == 4
        @test occursin("strain_chinese_detections,3,", read(summary, String))
        @test occursin("strain_chinese_deaths,2,", read(summary, String))
        header = split(readlines(daily)[1], ",")
        daily_values = split(readlines(daily)[2], ",")
        @test header[1:2] == ["simulation_day", "date"]
        @test "gt_daily_detections" in header
        @test "gt_daily_age_00_04_detections" in header
        @test "daily_variant_detections_chinese" in header
        @test daily_values[1:2] == ["1", "2020-09-02"]
        @test length(daily_values) == length(header)
        @test all(value -> tryparse(Int, value) !== nothing, daily_values[3:end])
        @test daily_values[findfirst(==("gt_daily_detections"), header)] == "10"
        @test daily_values[findfirst(==("daily_variant_detections_chinese"), header)] == "0"
        excluded_csv = joinpath(dir, "excluded_variants_daily.csv")
        write_daily_csv(excluded_csv, excluded_series; ground_truth=ground_truth)
        excluded_header = split(first(readlines(excluded_csv)), ",")
        @test !any(startswith(column, "daily_variant_") for column in excluded_header)
        short_daily = joinpath(dir, "short_gt_daily.csv")
        write_daily_csv(short_daily, series; ground_truth=Dict("daily_detections" => [10.0]))
        short_rows = readlines(short_daily)
        @test split(short_rows[3], ",")[findfirst(==("gt_daily_detections"), split(short_rows[1], ","))] == ""
        @test occursin("household_attributed_infections_approx", read(summary, String))
        @test occursin("start_date,2020-09-02", read(summary, String))
    end
end

@testset "Run report refresh helpers" begin
    mktempdir() do dir
        run_dir = joinpath(dir, "sample-run")
        gt_dir = joinpath(dir, "gt")
        mkpath(run_dir)
        write_gt_fixture(gt_dir)
        profile = joinpath(dir, "profile.toml")
        write(profile, "[temporal_constraints]\nsmoothness_weight = 0.3\n")

        for name in ("day_10_seed_complete", "day_10_seed_failed",
                     "day_10_seed_pending", "day_20_seed_complete")
            mkpath(joinpath(run_dir, name))
        end
        write(joinpath(run_dir, "day_10_seed_complete", "evaluation.json"),
              "{\"status\":\"completed\"}")
        write(joinpath(run_dir, "day_10_seed_complete", "output_daily.jld2"),
              "fixture")
        write(joinpath(run_dir, "day_10_seed_failed", "evaluation.json"),
              "{\"status\":\"failed\"}")
        write(joinpath(run_dir, "day_20_seed_complete", "evaluation.json"),
              "{\"status\":\"completed\"}")

        options = RunReport.parse_report_arguments([
            "--run-dir", run_dir, "--profile", profile, "--gt-dir", gt_dir,
            "--output-dir", joinpath(dir, "report"), "--force",
        ])
        @test options["force"]
        @test options["run-dir"] == run_dir
        @test options["output-dir"] == joinpath(dir, "report")
        @test RunReport.candidate_horizons(run_dir) == [10, 20]
        stable = [(
            run="day_10_seed_complete",
            replicate_runs=["day_10_seed_complete"],
        )]
        counts = RunReport.candidate_counts(run_dir, 10, stable)
        @test counts.completed == 1
        @test counts.failed == 1
        @test counts.unfinished == 1
        @test RunReport.stage_status(run_dir, 10, counts) ==
            "in progress; 1 completed, 1 failed, 1 unfinished"
        @test RunReport.temporal_penalty(Dict(), 10, Dict()) == 0.0

        slurm_batch = joinpath(run_dir, "slurm_day_30_round_1_test")
        complete_replicate = joinpath(slurm_batch, "candidate_0001_replicate_001_seed_101")
        failed_replicate = joinpath(slurm_batch, "candidate_0001_replicate_002_seed_202")
        mkpath(complete_replicate)
        mkpath(failed_replicate)
        write(joinpath(complete_replicate, "evaluation.json"),
              "{\"status\":\"completed\",\"score\":0.5}")
        write(joinpath(complete_replicate, "output_daily.jld2"), "fixture")
        write(joinpath(failed_replicate, "evaluation.json"),
              "{\"status\":\"failed\"}")
        @test RunReport.candidate_horizons(run_dir) == [10, 20, 30]
        @test RunReport.candidate_directories(run_dir, 30) ==
            [joinpath("slurm_day_30_round_1_test", "candidate_0001_replicate_001_seed_101"),
             joinpath("slurm_day_30_round_1_test", "candidate_0001_replicate_002_seed_202")]

        write(joinpath(gt_dir, "daily_age_total_detections.csv"), "day,value\n1,999\n")
        write(joinpath(gt_dir, "daily_age_total_deaths.csv"), "day,value\n1,777\n")
        mapping = Dict(RunReport.gt_file_mapping(gt_dir))
        @test mapping["daily_detections.csv"] == "daily_age_total_detections.csv"
        @test mapping["daily_deaths.csv"] == "daily_age_total_deaths.csv"
        mktempdir() do alias_dir
            RunReport.prepare_gt_alias(gt_dir, alias_dir)
            @test first(RunReport.TrajectoryVisualization.read_ground_truth_file(
                joinpath(alias_dir, "daily_detections.csv"))) == 999.0
            @test first(RunReport.TrajectoryVisualization.read_ground_truth_file(
                joinpath(alias_dir, "daily_deaths.csv"))) == 777.0
        end

        no_png_run_dir = joinpath(dir, "no-png-run")
        slurm_batch = joinpath(no_png_run_dir, "slurm_day_3_round_1_test")
        grouped_scores = Dict(
            "candidate_0001" => [0.2, 0.4, 0.6],
            "candidate_0002" => [0.35, 0.35, 0.35],
        )
        for (candidate_name, scores) in grouped_scores
            for (replicate, score) in enumerate(scores)
                candidate_dir = joinpath(
                    slurm_batch,
                    "$(candidate_name)_replicate_$(lpad(replicate, 3, '0'))_seed_$(100 + replicate)",
                )
                mkpath(candidate_dir)
                open(joinpath(candidate_dir, "evaluation.json"), "w") do io
                    JSON.print(io, Dict(
                        "status" => "completed",
                        "score" => score,
                        "dark_figure" => Dict(
                            "ratio" => score * 10,
                            "recent" => Dict("ratio" => score * 8),
                        ),
                    ))
                end
                write(joinpath(candidate_dir, "config_candidate.json"), "{}")
                write_report_trajectory(joinpath(candidate_dir, "output_daily.jld2"))
            end
        end
        candidate_attack_path = joinpath(
            slurm_batch, "candidate_0002_replicate_001_seed_101",
            "household_attack_rate.json",
        )
        open(candidate_attack_path, "w") do io
            JSON.print(io, Dict(
                "method" => "single_introduction",
                "horizon" => 3,
                "followup_days" => 14,
                "trajectories" => [
                    Dict(
                        "trajectory_id" => 1,
                        "households" => Dict(
                            "households" => 100,
                            "contacts" => 125,
                            "secondary_cases" => 31,
                            "attack_rate" => 0.2456668768544807,
                        ),
                        "care_units" => Dict(
                            "households" => 96,
                            "contacts" => 2739,
                            "secondary_cases" => 595,
                            "attack_rate" => 0.217232566630157,
                        ),
                    ),
                ],
            ))
        end
        @test RunReport.candidate_horizons(no_png_run_dir) == [3]
        scored_candidates = RunReport.candidate_scores(
            no_png_run_dir, 3, Dict("temporal_constraints" => Dict()),
        )
        @test length(scored_candidates) == 2
        @test RunReport.best_run(scored_candidates, 3).data_score == 0.35
        @test RunReport.best_run(scored_candidates, 3).completed_replicates == 3
        @test RunReport.best_run(scored_candidates, 3).run ==
            joinpath("slurm_day_3_round_1_test",
                     "candidate_0002_replicate_001_seed_101")
        @test RunReport.best_run(scored_candidates, 3).dark_figure == 3.5
        @test RunReport.best_run(scored_candidates, 3).recent_dark_figure == 2.8
        @test RunReport.best_run(scored_candidates, 3).dark_figure_status ==
            "within target"
        open(joinpath(dir, "screen_result.json"), "w") do io
            JSON.print(io, Dict("evaluations" => [
                Dict("metrics" => Dict("attack_rate" => 0.25)),
            ]))
        end
        screen_evaluation_dir = joinpath(dir, "screen", "day_3")
        mkpath(screen_evaluation_dir)
        open(joinpath(screen_evaluation_dir, "evaluation.json"), "w") do io
            JSON.print(io, Dict("dark_figure" => Dict(
                "ratio" => 3.1,
                "status" => "within_target",
                "infections" => 31,
                "detections" => 10,
                "recent" => Dict("ratio" => 2.9, "status" => "available"),
            )))
        end
        attack_rates = RunReport.saved_household_attack_rates(no_png_run_dir)
        @test length(attack_rates) == 1
        @test only(attack_rates).attack_rate == 0.25
        candidate_attack_rates = RunReport.candidate_household_attack_rates(no_png_run_dir)
        @test length(candidate_attack_rates) == 2
        @test all(row -> row.horizon == 3, candidate_attack_rates)
        household_rate = only(filter(row -> row.population == "Households",
                                     candidate_attack_rates))
        @test household_rate.attack_rate == 0.2456668768544807
        @test household_rate.households == 100
        candidate_attack_summary =
            RunReport.summarize_candidate_household_attack_rates(candidate_attack_rates)
        @test length(candidate_attack_summary) == 2
        @test only(filter(row -> row.population == "Care units",
                          candidate_attack_summary)).evaluations == 1
        screen_dark_rows = RunReport.saved_screen_dark_figures(no_png_run_dir)
        @test length(screen_dark_rows) == 1
        @test only(screen_dark_rows).ratio == 3.1
        @test only(screen_dark_rows).recent_ratio == 2.9
        strain_rows = RunReport.selected_strain_statistics(
            Dict(3 => RunReport.best_run(scored_candidates, 3)), [3],
        )
        @test length(strain_rows) == 1
        @test only(strain_rows).strain == "chinese"
        @test only(strain_rows).detections == 6
        @test only(strain_rows).deaths == 1
        no_png_report_dir = joinpath(dir, "no-png-report")
        no_png_options = RunReport.parse_report_arguments([
            "--run-dir", no_png_run_dir,
            "--profile", profile,
            "--gt-dir", gt_dir,
            "--output-dir", no_png_report_dir,
            "--no-png",
        ])
        @test !no_png_options["include-png"]

        old_path = get(ENV, "PATH", "")
        ENV["PATH"] = mktempdir()
        try
            @test Sys.which("rsvg-convert") === nothing
            RunReport.refresh_report([
                "--run-dir", no_png_run_dir,
                "--profile", profile,
                "--gt-dir", gt_dir,
                "--output-dir", no_png_report_dir,
                "--title", "SVG-only report",
                "--no-png",
            ])
        finally
            ENV["PATH"] = old_path
        end
        no_png_files = String[]
        for (directory, _, files) in walkdir(no_png_report_dir), filename in files
            endswith(filename, ".png") && push!(no_png_files, joinpath(directory, filename))
        end
        @test isempty(no_png_files)
        @test isfile(joinpath(no_png_report_dir, "inputs", "no-png-run_best_detections_vs_gt.svg"))
        @test isfile(joinpath(no_png_report_dir, "dashboards", "day_3", "trajectory_dashboard.svg"))
        no_png_index = read(joinpath(no_png_report_dir, "index.html"), String)
        @test occursin("no-png-run_best_detections_vs_gt.svg", no_png_index)
        @test !occursin("no-png-run_best_detections_vs_gt.png", no_png_index)
        @test occursin("candidate_0002_replicate_001_seed_101", no_png_index)
        @test occursin("Dark figure", no_png_index)
        @test occursin("3.5000", no_png_index)
        @test occursin("Recent dark figure", no_png_index)
        @test occursin("2.8000", no_png_index)
        @test occursin("Household attack rate", no_png_index)
        @test occursin("0.250000", no_png_index)
        @test occursin("24.57%", no_png_index)
        @test occursin("21.72%", no_png_index)
        @test occursin("household attack rates by horizon",
                       lowercase(read(joinpath(no_png_report_dir, "inputs",
                           "no-png-run_candidate_household_attack_rates.svg"), String)))
        @test occursin("Screening dark-figure statistics", no_png_index)
        @test occursin("3.1000", no_png_index)
        @test occursin("2.9000", no_png_index)
        @test !occursin("Strain-specific statistics", no_png_index)
        dashboard_dir = joinpath(no_png_report_dir, "dashboards", "day_3")
        dashboard_svg = read(joinpath(dashboard_dir, "trajectory_dashboard.svg"), String)
        @test occursin("Cumulative detections and deaths by strain", dashboard_svg)
        @test occursin(">Chinese<", dashboard_svg)
        @test occursin("Detections by strain (7-day average)", dashboard_svg)
        dashboard_summary = read(joinpath(dashboard_dir, "trajectory_summary.csv"), String)
        @test occursin("strain_chinese_detections,6,", dashboard_summary)
        @test occursin("strain_chinese_deaths,1,", dashboard_summary)
        @test isfile(joinpath(no_png_report_dir, "inputs", "no-png-run_screen_dark_figure.csv"))
        strain_csv = joinpath(no_png_report_dir, "inputs", "no-png-run_strain_statistics.csv")
        @test occursin("\"chinese\",\"6\",\"1\"", read(strain_csv, String))
        @test isfile(joinpath(no_png_report_dir, "inputs", "no-png-run_household_attack_rates.csv"))
        candidate_rate_csv = read(joinpath(no_png_report_dir, "inputs",
            "no-png-run_candidate_household_attack_rates.csv"), String)
        @test occursin("\"Households\"", candidate_rate_csv)
        @test occursin("\"0.245667\"", candidate_rate_csv)
        @test occursin("dark_figure,recent_dark_figure,dark_figure_status",
                       read(joinpath(no_png_report_dir, "partial_candidate_summary.csv"), String))
    end
end

@testset "episode report takes precedence over a stale variant sidecar" begin
    mktempdir() do directory
        file = joinpath(directory, "output_daily.jld2")
        write_report_trajectory(file)
        jldopen(file, "a+") do f
            group = f["1"]
            group["daily_first_infections"] = [10, 10, 9]
            group["daily_reinfections"] = [0, 1, 3]
            group["daily_variant_infections_chinese"] = [9, 10, 11]
            group["daily_variant_infections_omicron"] = [1, 1, 1]
            group["daily_variant_reinfections_chinese"] = [0, 1, 3]
            group["daily_variant_detections_omicron"] = [1, 1, 1]
        end
        jldopen(joinpath(directory, "strain_daily.jld2"), "w") do f
            group = JLD2.Group(f, "1")
            group["daily_variant_detections_omicron"] = [100, 100, 100]
        end
        series = read_trajectory(file, 1)
        @test series["daily_variant_detections_omicron"] == [1, 1, 1]
        @test series["daily_reinfections"] == [0, 1, 3]
        @test read_trajectory(file, 1; include_variants=false)["daily_first_infections"] == [10, 10, 9]
        csv = joinpath(directory, "daily.csv")
        write_daily_csv(csv, series)
        @test occursin("daily_first_infections,daily_reinfections", readline(csv))
        svg = joinpath(directory, "dashboard.svg")
        stats = draw_dashboard(svg, series, "episodes", 1)
        @test stats.first_infections + stats.reinfections == stats.infections == 33
        @test occursin("Cumulative events", read(svg, String))
        summary = joinpath(directory, "summary.csv")
        write_summary_csv(summary, stats, "episodes", 1)
        @test occursin(",first_infections,29,", read(summary, String))
        @test occursin(",reinfections,4,", read(summary, String))
        jldopen(file, "a+") do f
            f["1"]["daily_variant_deaths_omicron"] = [0, 1, 0]
        end
        @test_throws ErrorException read_trajectory(file, 1)
    end
end

@testset "standalone dashboards use the same aggregate GT as the fit report" begin
    mktempdir() do directory
        expected = write_gt_fixture(directory)
        write(joinpath(directory, "daily_age_total_detections.csv"), "day,value\n1,77\n")
        write(joinpath(directory, "daily_age_total_deaths.csv"), "day,value\n1,8\n")
        series = read_ground_truth_data(directory)
        @test series["daily_detections"] == [77]
        @test series["daily_deaths"] == [8]
        @test series["daily_hospitalizations"] == expected["daily_hospitalizations"]
    end
end

include(joinpath(@__DIR__, "..", "scripts", "transmission_report.jl"))
@testset "Transmission dashboard" begin
    mktempdir() do dir
        file = joinpath(dir, "run.json")
        write(file, JSON.json(Dict("schema"=>"mocos-timing-1", "seed"=>1,
                                    "limit"=>240, "last_event"=>240, "rows"=>[])))
        html = transmission_dashboard([file])
        @test occursin("mocos-timing-1", html)
        @test !occursin("__RUNS__", html)
        @test_throws ErrorException transmission_dashboard([file,file])
    end
end
