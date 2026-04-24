"""
Run stochastic simulations on RACIPE parameter sets
"""

using Pkg
Pkg.activate(".")

using Plots
using DataFrames
using CSV
using Statistics
using Random

# Ensure directories exist
for dir in ["figures", "results"]
    mkpath(dir)
end
sourceDir = "/Users/kishorehari/Desktop/PostDoc/Abhay_Lakshmi/RACIPEdata/"
include(sourceDir*"src/RACIPEdata.jl")
using .RACIPEdata

include(sourceDir*"src/StochasticSimulations.jl")
using .StochasticSimulations

# ============================================================
# CONFIGURATION
# ============================================================

# Input files
PRS_FILE = sourceDir*"data/TS.prs"
TOPO_FILE = sourceDir*"data/TS.topo"
PARAMETERS_FILE = sourceDir*"data/TS_parameters.dat"
SOLUTIONS_FILE = sourceDir*"data/TS_solution.dat"
ODE_FILE = sourceDir*"src/TS_ode.jl"  # Generated ODE system

# Simulation parameters
NUM_SIMS = 25                    # Number of simulations per noise level
TSPAN = (0.0, 1000.0)           # Total simulation time
NOISE_LEVELS = [0.0, 0.001, 0.005, 0.01, 0.1]  # sigma values to test

# Which parameter sets to use?
USE_PARAMETER_IDS = [1,3,4,7,9,11,17]   # Use specific RACIPE parameter sets
# Or use: USE_ALL_BISTABLE = true

# ============================================================
# LOAD DATA AND ODE SYSTEM
# ============================================================

println("="^60)
println("STOCHASTIC SIMULATION ANALYSIS")
println("="^60)

# Load RACIPE data
println("\nLoading RACIPE data...")
prs = read_prs(PRS_FILE)
topo = read_topo(TOPO_FILE)
params_data = read_parameters(PARAMETERS_FILE, prs)
solutions_data = read_solutions(SOLUTIONS_FILE, prs)
racipe_means = get_mean_expression(solutions_data; weight_by_frequency=true)

# Load generated ODE system
println("Loading ODE system from $ODE_FILE...")
if !isfile(ODE_FILE)
    error("ODE file not found. Generate it first with ODEgenerator.jl")
end

include("$ODE_FILE")  # This defines ode_system! and NODE_NAMES

println("  Nodes: $NODE_NAMES")
println("  Total parameter sets available: $(size(params_data.data,1))")
racipe_thresholds = [first(racipe_means[racipe_means.Node .== node, :MeanExpression]) 
                     for node in NODE_NAMES]

# Identify lambda (fold-change) parameter indices
lambda_indices, max_lambdas = get_lambda_indices_from_topology(prs.names)
println("  Fold-change parameter indices: $lambda_indices")
println("  Parameters to perturb:")
for idx in lambda_indices
    println("    [$idx] $(prs.names[idx])")
end

# ============================================================
# SELECT PARAMETER SETS TO ANALYZE
# ============================================================

param_ids_to_analyze = USE_PARAMETER_IDS

println("\n" * "="^60)
println("ANALYZING $(length(param_ids_to_analyze)) PARAMETER SET(S)")
println("="^60)

# ============================================================
# RUN STOCHASTIC SIMULATIONS
# ============================================================

for param_id in param_ids_to_analyze
    println("\n" * "╔" * "═"^58 * "╗")
    println("║  PARAMETER SET $param_id" * " "^(47-length(string(param_id))) * "║")
    println("╚" * "═"^58 * "╝")
    
    # Get parameter vector for this parameter set
    param_row = params_data.data[params_data.data.ParamID .== param_id, :]
    if nrow(param_row) == 0
        @warn "Parameter ID $param_id not found, skipping"
        continue
    end
    
    # Extract parameter values
    param_vector = Float64[]
    for param_name in prs.names
        push!(param_vector, param_row[1, Symbol(param_name)])
    end

    sol_rows = solutions_data.data[solutions_data.data.ParamID .== param_id, :]
    u0List = Vector{Vector{Float64}}()
    for row in eachrow(sol_rows)
        u0 = Vector{Float64}()
        for node in NODE_NAMES
            push!(u0, 2^row[Symbol(node)])
        end
        push!(u0List, u0)
    end
    
    println("\nParameter set info:")
    println("  Number of steady states: $(param_row[1, :NumStates])")
    println(u0List)
    # Run analysis for all noise levels
    all_results, summary_df = analyze_noise_effects(
        ode_system!,
        param_vector,
        prs.names,
        lambda_indices,
        NODE_NAMES,
        sigma_values=NOISE_LEVELS,
        num_sims=NUM_SIMS,
        tspan=TSPAN,
        u0List=u0List,
        racipe_thresholds=racipe_thresholds,
        max_lambdas=max_lambdas
    )
    
    # Print summary
    println("\n" * "="^60)
    println("RESULTS SUMMARY FOR PARAMETER $param_id")
    println("="^60)
    println(summary_df)
    
    # Save results
    CSV.write("results/stochastic_param$(param_id)_summary.csv", summary_df)
    println("\n✓ Saved: results/stochastic_param$(param_id)_summary.csv")
    
    # ============================================================
    # VISUALIZATIONS
    # ============================================================
    
    println("\nCreating visualizations...")
    
    # Plot 1: Example trajectories for sigma=0.1
    if haskey(all_results, 0.1)
        result_example = all_results[0.1][1]  # First simulation
        p1 = plot_trajectories(result_example, NODE_NAMES, max_time=100.0)
        plot!(p1, plot_title="Parameter $param_id: Example Trajectory (sigma=0.1)")
        savefig(p1, "figures/param$(param_id)_trajectory.png")
        println("  ✓ Saved: figures/param$(param_id)_trajectory.png")
    end
    
    # Plot 2: MRT vs noise level
    p2 = plot_mrt_comparison(all_results, NODE_NAMES)
    plot!(p2, plot_title="Parameter $param_id: MRT vs Noise")
    savefig(p2, "figures/param$(param_id)_mrt_vs_noise.png")
    println("  ✓ Saved: figures/param$(param_id)_mrt_vs_noise.png")
    
    # Plot 3: Switching events vs noise
    p3 = plot_switches_vs_noise(all_results)
    plot!(p3, plot_title="Parameter $param_id: Switches vs Noise")
    savefig(p3, "figures/param$(param_id)_switches_vs_noise.png")
    println("  ✓ Saved: figures/param$(param_id)_switches_vs_noise.png")
    
    # Plot 4: MRT distribution for each noise level
    p4 = plot(layout=(1, length(NOISE_LEVELS)), size=(300*length(NOISE_LEVELS), 400))
    
    for (i, sigma) in enumerate(NOISE_LEVELS)
        results = all_results[sigma]
        mean_mrt = aggregate_mrt(results)
        
        states = [string(s) for s in keys(mean_mrt)]
        mrts = collect(values(mean_mrt))
        
        bar!(p4[i], states, mrts, 
             title="sigma=$sigma",
             xlabel="State",
             ylabel="MRT",
             legend=false,
             xrotation=45)
    end
    
    # plot!(p4, plot_title="Parameter $param_id: MRT Distribution")
    savefig(p4, "figures/param$(param_id)_mrt_distribution.png")
    println("  ✓ Saved: figures/param$(param_id)_mrt_distribution.png")
    
    # Plot 5: Phase space colored by dominant state
    if length(NODE_NAMES) == 2
        p5 = plot(size=(800, 400), layout=(1, 2))
        
        # Deterministic (sigma=0.0)
        if haskey(all_results, 0.0)
            for result in all_results[0.0][1:min(5, length(all_results[0.0]))]
                plot!(p5[1], result.states[1, :], result.states[2, :],
                      alpha=0.5, label="", color=:blue)
            end
            plot!(p5[1], title="Deterministic (sigma=0.0)",
                  xlabel=NODE_NAMES[1], ylabel=NODE_NAMES[2])
        end
        
        # Stochastic (sigma=0.1)
        if haskey(all_results, 0.1)
            for result in all_results[0.1][1:min(5, length(all_results[0.1]))]
                plot!(p5[2], result.states[1, :], result.states[2, :],
                      alpha=0.5, label="", color=:red)
            end
            plot!(p5[2], title="Stochastic (sigma=0.1)",
                  xlabel=NODE_NAMES[1], ylabel=NODE_NAMES[2])
        end
        
        plot!(p5, plot_title="Parameter $param_id: Phase Space")
        savefig(p5, "figures/param$(param_id)_phase_space.png")
        println("  ✓ Saved: figures/param$(param_id)_phase_space.png")
    end
end

println("\n" * "="^60)
println("✅ STOCHASTIC ANALYSIS COMPLETE!")
println("="^60)
println("\nResults saved to:")
println("  📊 results/stochastic_param*_summary.csv")
println("  📈 figures/param*_*.png")
