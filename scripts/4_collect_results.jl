using CSV
using DataFrames
using JSON

sourceDir = get(ENV, "RACIPE_SOURCE", pwd())*"/"
include(joinpath(sourceDir*"scripts/parse_args.jl"))
include(joinpath(sourceDir*"scripts/config_utils.jl"))

# ============================================================
# PARSE ARGUMENTS
# ============================================================

args = parse_named_args(defaults=Dict(
    "work-dir" => "work",
    "output-dir" => "results",
    "network" => "TS",
    "noise-mode" => "Additive"
))
# NOISE_MODE = get_arg(args, "noise-mode", "Additive")
# NETWORK = get_arg(args, "network", "TS")
WORK_DIR = get_arg(args, "work-dir", "work")
println(WORK_DIR)
# WORK_DIR = joinpath(NOISE_MODE, NETWORK, WORKDIR)
OUTPUT_DIR = joinpath(WORK_DIR, "results")
println(OUTPUT_DIR)
# OUTPUT_DIR = joinpath(NOISE_MODE, NETWORK, OUTPUT_DIR)

println("="^70)
println("COLLECTING RESULTS")
println("="^70)

# ============================================================
# LOAD CONFIGURATION
# ============================================================

param_file = joinpath(WORK_DIR, "selected_parameters.jld2")
if !isfile(param_file)
    error("Parameter file not found: $param_file")
end

param_data = load_parameter_config(param_file)
all_param_ids = param_data["param_ids"]
println("Expected parameters: $(length(all_param_ids))")

# ============================================================
# COLLECT RESULTS
# ============================================================

results_dir = joinpath(WORK_DIR, "results")

if !isdir(results_dir)
    error("Results directory not found: $results_dir\nRun analysis first")
end

result_files = [joinpath(results_dir, "param_$(id).csv") for id in all_param_ids]
transition_files = [joinpath(results_dir, "param_$(id)_transitions.csv") for id in all_param_ids]
found_files = filter(isfile, result_files)
found_files_trans = filter(isfile, transition_files)

println("Found results: $(length(found_files)) / $(length(all_param_ids))")

if length(found_files) == 0
    error("No result files found!")
end

if length(found_files) < length(all_param_ids)
    missing = setdiff(all_param_ids, [parse(Int, match(r"param_(\d+)", f).captures[1]) for f in found_files])
    @warn "Missing results for parameters: $missing"
end

# Load and combine
println("\nCombining results...")
all_results = DataFrame()
transition_results = DataFrame()
for file in found_files
    df = CSV.read(file, DataFrame)
    if any(ismissing, df.ParamID)
        @warn "Bad file: $file"
        continue
    end
    append!(all_results, df, promote = true)
end

for file in found_files_trans
    df = CSV.read(file, DataFrame)
    append!(transition_results, df, promote = true)
end

println("Total rows: $(nrow(all_results))")

# ============================================================
# SAVE COMBINED RESULTS
# ============================================================

mkpath(OUTPUT_DIR)
output_file = joinpath(OUTPUT_DIR, "all_parameters_results.csv")
CSV.write(output_file, all_results)
CSV.write(replace(output_file, "_results.csv" => "_transitions.csv"), transition_results)
println("\n" * "="^70)
println("✓ RESULTS COLLECTED")
println("="^70)
println("Saved to: $output_file")
println("\nNext step: julia scripts/5_create_plots.jl")