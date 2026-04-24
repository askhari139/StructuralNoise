"""
Run stochastic analysis on multiple RACIPE parameter sets
Useful for analyzing bistable parameters, monostable, etc.
"""

using Pkg
Pkg.activate(".")

using Plots
using DataFrames
using CSV
using Statistics

include("../src/RACIPEdata.jl")
using .RACIPEdata

include("../src/StochasticSimulations.jl")
using .StochasticSimulations

# ============================================================
# CONFIGURATION
# ============================================================

PRS_FILE = "data/TS.prs"
TOPO_FILE = "data/TS.topo"
SOLUTION_FILE = "data/TS_solution.dat"
PARAMETERS_FILE = "data/TS_parameters.dat"
ODE_FILE = "src/TS_ode.jl"

# Analysis parameters
NUM_SIMS = 10                    # Fewer sims for batch mode
NOISE_LEVEL = 0.1                # Single noise level for batch
TSPAN = (0.0, 1000.0)

# Filter criteria (choose one)
FILTER_TYPE = :bistable          # :all, :bistable, :monostable, :custom
MAX_PARAMS_TO_ANALYZE = 10       # Limit for computational efficiency

# ============================================================
# LOAD AND FILTER DATA
# ============================================================

println("Loading data...")
prs = read_prs(PRS_FILE)
topo = read_topo(TOPO_FILE)
solutions = read_solutions(SOLUTION_FILE, prs)
params = read_parameters(PARAMETERS_FILE, prs)

# Load ODE system
include("../$ODE_FILE")

# Get lambda indices
lambda_indices = get_lambda_indices_from_topology(prs.names)

# Filter parameters
if FILTER_TYPE == :bistable
    println("Filtering for bistable parameters...")
    filtered_params, filtered_sol = filter_parameters(params, solutions, num_states=2)
elseif FILTER_TYPE == :monostable
    println("Filtering for monostable parameters...")
    filtered_params, filtered_sol = filter_parameters(params, solutions, num_states=1)
elseif FILTER_TYPE == :custom
    println("Applying custom filter...")
    # Example: strong inhibition
    filtered_params, filtered_sol = filter_parameters(
        params, solutions,
        num_states=2,
        custom_filter = row -> begin
            inh_ba = row[Symbol("Inh_of_BToA")]
            inh_ab = row[Symbol("Inh_of_AToB")]
            return (inh_ba < 0.05) && (inh_ab < 0.05)
        end
    )
else  # :all
    println("Using all parameters...")
    filtered_params = params
end

# Limit number to analyze
param_ids = filtered_params.data.ParamID[1:min(MAX_PARAMS_TO_ANALYZE, end)]
println("Analyzing $(length(param_ids)) parameter sets at sigma=$NOISE_LEVEL")

# ============================================================
# BATCH ANALYSIS
# ============================================================

batch_results = DataFrame(
    ParamID = Int[],
    NumStates = Int[],
    Noise = Float64[],
    MeanSwitches = Float64[],
    StdSwitches = Float64[],
    DominantState = String[],
    DominantMRT = Float64[]
)

for (idx, param_id) in enumerate(param_ids)
    println("\n[$idx/$(length(param_ids))] Analyzing parameter $param_id...")
    
    # Get parameter vector
    param_row = filtered_params.data[filtered_params.data.ParamID .== param_id, :]
    param_vector = [param_row[1, Symbol(name)] for name in prs.names]
    num_states = param_row[1, :NumStates]
    
    try
        # Run simulations
        results = run_multiple_stochastic_simulations(
            ode_system!,
            param_vector,
            lambda_indices,
            NODE_NAMES,
            num_sims=NUM_SIMS,
            tspan=TSPAN,
            sigma=NOISE_LEVEL
        )
        
        # Aggregate results
        mean_mrt = aggregate_mrt(results)
        switches = [r.switches for r in results]
        
        # Find dominant state
        dominant_state, dominant_mrt = findmax(mean_mrt)
        
        # Store results
        push!(batch_results, (
            ParamID = param_id,
            NumStates = num_states,
            Noise = NOISE_LEVEL,
            MeanSwitches = mean(switches),
            StdSwitches = std(switches),
            DominantState = string(dominant_state),
            DominantMRT = dominant_mrt
        ))
        
    catch e
        @warn "Error analyzing parameter $param_id: $e"
    end
end

# ============================================================
# SUMMARY AND VISUALIZATION
# ============================================================

println("\n" * "="^60)
println("BATCH ANALYSIS RESULTS")
println("="^60)
println(batch_results)

# Save results
CSV.write("results/batch_stochastic_analysis.csv", batch_results)
println("\n✓ Saved: results/batch_stochastic_analysis.csv")

# Visualization: Switches by number of steady states
p1 = boxplot(string.(batch_results.NumStates), batch_results.MeanSwitches,
            xlabel="Number of Steady States",
            ylabel="Mean Switching Events",
            title="Switching Events by Stability Type (sigma=$NOISE_LEVEL)",
            legend=false)
savefig(p1, "figures/batch_switches_by_states.png")
println("✓ Saved: figures/batch_switches_by_states.png")

# Visualization: MRT of dominant state
p2 = scatter(batch_results.ParamID, batch_results.DominantMRT,
            group=batch_results.NumStates,
            xlabel="Parameter ID",
            ylabel="Dominant State MRT",
            title="Stability of Dominant State",
            legend=:topright,
            markersize=6)
savefig(p2, "figures/batch_dominant_mrt.png")
println("✓ Saved: figures/batch_dominant_mrt.png")

println("\n✅ Batch analysis complete!")
