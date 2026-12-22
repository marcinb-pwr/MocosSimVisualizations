using JSON

function transmission_dashboard(paths)
    isempty(paths) && error("Supply at least one timing JSON")
    runs = JSON.parsefile.(paths)
    all(r -> r["schema"] == "mocos-timing-1", runs) || error("Unknown timing schema")
    length(unique([r["seed"] for r in runs])) == length(runs) || error("Duplicate seed")
    length(unique([r["limit"] for r in runs])) == 1 || error("Different observation limits")
    template = read(joinpath(@__DIR__, "transmission.html"), String)
    replace(template, "__RUNS__" => replace(JSON.json(runs), "<" => "\\u003c"))
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) >= 2 || error("Usage: transmission_report.jl output.html timing_*.json")
    endswith(lowercase(ARGS[1]), ".html") || error("Expected an HTML output path")
    write(ARGS[1], transmission_dashboard(ARGS[2:end]))
end
