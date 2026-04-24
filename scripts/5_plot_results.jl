using CSV
using DataFrames
using Plots
using Statistics
using JSON

sourceDir = get(ENV, "RACIPE_SOURCE", pwd())*"/"
include(joinpath(sourceDir*"scripts/parse_args.jl"))
include(joinpath(sourceDir*"scripts/config_utils.jl"))


# Disable plot display
ENV["GKSwstype"] = "nul"
gr(show=false)

# ============================================================
# PARSE ARGUMENTS
# ============================================================

args = parse_named_args(defaults=Dict(
    "results-file" => "all_parameters_results.csv",
    "results-dir" => "results",
    "output-dir" => "figures",
    "work-dir" => "work",
    "network" => "TS",
    "noise-mode" => "Additive"
))

RESULTS_FILE = get_arg(args, "results-file", "all_parameters_results.csv")
# NOISE_MODE = get_arg(args, "noise-mode", "Additive")
# NETWORK = get_arg(args, "network", "TS")
WORK_DIR = get_arg(args, "work-dir", "work")
# WORK_DIR = joinpath(NOISE_MODE, NETWORK, WORKDIR)
# OUTPUT_DIR = get_arg(args, "output-dir", "figures")
# OUTPUT_DIR = joinpath(NOISE_MODE, NETWORK, OUTPUT_DIR)
RESULTS_DIR = WORK_DIR
RESULTS_FILE = joinpath(WORK_DIR, RESULTS_FILE)
OUTPUT_DIR = join(WORK_DIR, "figures")

println("="^70)
println("CREATING PLOTS")
println("="^70)

# ============================================================
# LOAD DATA
# ============================================================

if !isfile(RESULTS_FILE)
    error("Results file not found: $RESULTS_FILE\nRun: julia scripts/4_collect_results.jl")
end

println("Loading results from: $RESULTS_FILE")
all_results_df = CSV.read(RESULTS_FILE, DataFrame)

# Load config for noise levels
job_config = load_job_config(joinpath(WORK_DIR, "job_config.jld2"))
NOISE_LEVELS = job_config["noise_levels"]

println("  Total rows: $(nrow(all_results_df))")
println("  Parameters: $(length(unique(all_results_df.ParamID)))")
println("  Noise levels: $NOISE_LEVELS")

# Create output directories
mkpath(OUTPUT_DIR)
mkpath(joinpath(OUTPUT_DIR, "summary"))

# ============================================================
# HELPER FUNCTIONS
# ============================================================

function lt(ns)
    return log2.(0.0001 .+ ns) .- minimum(log2.(0.0001 .+ ns))
end

function get_plot_data(df, param_type, state)
    subset = df[(df.ParamType .== param_type) .& (df.State .== state), :]
    if nrow(subset) == 0
        return Float64[], Float64[], Float64[]
    end
    return subset.NoiseLevel, subset.MeanRelMRT, subset.StdRelMRT
end

# ============================================================
# AGGREGATE STATISTICS
# ============================================================

println("\nCalculating aggregate statistics...")

grouped = groupby(all_results_df, [:ParamType, :NoiseLevel, :State])
aggregate_stats = combine(grouped) do group
    (
        MeanMRT = mean(group.MRT),
        StdMRT = std(group.MRT),
        MeanRelMRT = mean(group.RelativeMRT),
        StdRelMRT = std(group.RelativeMRT),
        MeanSwitches = mean(group.MeanSwitches),
        StdSwitches = std(group.StdSwitches),
        Count = nrow(group)
    )
end

CSV.write(joinpath(OUTPUT_DIR, "aggregate_statistics.csv"), aggregate_stats)

# ============================================================
# CREATE PLOTS
# ============================================================

println("\nGenerating plots...")

all_states = unique(all_results_df.State)
nsMod = lt(NOISE_LEVELS)

# Get parameter types present
param_types = unique(all_results_df.ParamType)
category_map = Dict(
    "monostable" => ("Monostable", :blue, :circle),
    "bistable" => ("Bistable", :red, :square),
    "tristable" => ("Tristable", :green, :triangle),
    "tetrastable" => ("Tetrastable", :violet, :rhombus)
)

present_types = [category_map[t] for t in param_types if haskey(category_map, t)]

# Plot for each parameter type
for (param_type, color, marker) in present_types
    println("  Creating plots for $param_type...")
    
    # MRT plot
    p1 = plot(
        xlabel="Noise level (sigma)",
        ylabel="Relative MRT (vs deterministic)",
        title="$param_type: MRT vs Noise",
        legend=:best,
        size=(800, 600),
        grid=true,
        minorgrid=true,
        xticks=(nsMod, string.(NOISE_LEVELS))
    )
    
    for state in all_states
        noise, mean_rel_mrt, std_rel_mrt = get_plot_data(aggregate_stats, lowercase(param_type), state)
        
        if !isempty(noise)
            plot!(p1, lt(noise), mean_rel_mrt,
                ribbon=std_rel_mrt,
                marker=:circle,
                linewidth=2,
                label="State $state",
                fillalpha=0.3)
        end
    end
    
    hline!([1.0], linestyle=:dash, color=:black, label="No change", linewidth=1)
    savefig(p1, joinpath(OUTPUT_DIR, "summary", "$(lowercase(param_type))_relative_mrt.png"))
    
    # Switches plot
    type_switches = aggregate_stats[aggregate_stats.ParamType .== lowercase(param_type), :]
    type_switches_unique = unique(type_switches, [:NoiseLevel])
    
    p2 = plot(
        xlabel="Noise level (sigma)",
        ylabel="Mean switching events",
        title="$param_type: Switching Events vs Noise",
        legend=false,
        size=(800, 600),
        grid=true,
        minorgrid=true,
        xticks=(nsMod, string.(NOISE_LEVELS))
    )
    
    plot!(p2, lt(type_switches_unique.NoiseLevel),
        type_switches_unique.MeanSwitches,
        ribbon=type_switches_unique.StdSwitches,
        marker=:circle,
        linewidth=2,
        color=:blue,
        fillalpha=0.3)
    
    savefig(p2, joinpath(OUTPUT_DIR, "summary", "$(lowercase(param_type))_switches.png"))
end

# Comparison plots
if length(present_types) > 1
    println("  Creating comparison plots...")
    
    # MRT comparison
    p_comp = plot(
        xlabel="Noise level (sigma)",
        ylabel="Relative MRT",
        title="Comparison: Dominant State MRT",
        xscale=:log10,
        legend=:best,
        size=(800, 600),
        grid=true,
        minorgrid=true
    )
    
    for (param_type, color, marker) in present_types
        type_data = aggregate_stats[aggregate_stats.ParamType .== lowercase(param_type), :]
        det_data = type_data[type_data.NoiseLevel .== 0.0, :]
        
        if nrow(det_data) > 0
            dominant_state = det_data[argmax(det_data.MeanMRT), :State]
            state_data = type_data[type_data.State .== dominant_state, :]
            nonzero_mask = state_data.NoiseLevel .> 0
            
            if sum(nonzero_mask) > 0
                plot!(p_comp,
                    state_data.NoiseLevel[nonzero_mask],
                    state_data.MeanRelMRT[nonzero_mask],
                    ribbon=state_data.StdRelMRT[nonzero_mask],
                    marker=marker,
                    linewidth=2,
                    label="$param_type (state $dominant_state)",
                    color=color,
                    fillalpha=0.3,
                    markersize=6)
            end
        end
    end
    
    hline!([1.0], linestyle=:dash, color=:black, label="No change", alpha=0.5)
    savefig(p_comp, joinpath(OUTPUT_DIR, "summary", "comparison_mrt.png"))
    
    # Switches comparison
    p_switch = plot(
        xlabel="Noise level (sigma)",
        ylabel="Mean switching events",
        title="Comparison: Switching Events",
        legend=:topleft,
        size=(800, 600),
        grid=true,
        minorgrid=true,
        xticks=(nsMod, string.(NOISE_LEVELS))
    )
    
    for (param_type, color, marker) in present_types
        type_data = aggregate_stats[aggregate_stats.ParamType .== lowercase(param_type), :]
        unique_data = unique(type_data, [:NoiseLevel])
        
        plot!(p_switch, lt(unique_data.NoiseLevel),
            unique_data.MeanSwitches,
            ribbon=unique_data.StdSwitches,
            marker=marker,
            linewidth=2,
            label=param_type,
            color=color,
            fillalpha=0.3)
    end
    
    savefig(p_switch, joinpath(OUTPUT_DIR, "summary", "comparison_switches.png"))
end

println("\n" * "="^70)
println("✓ PLOTS CREATED")
println("="^70)
println("Saved to: $OUTPUT_DIR/")
println("\n📊 Summary plots:")
for (param_type, _, _) in present_types
    println("  • $(lowercase(param_type))_relative_mrt.png")
    println("  • $(lowercase(param_type))_switches.png")
end
if length(present_types) > 1
    println("  • comparison_mrt.png")
    println("  • comparison_switches.png")
end