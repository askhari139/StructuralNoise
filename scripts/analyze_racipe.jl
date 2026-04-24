"""
Main analysis script for RACIPE data
"""

using Pkg
Pkg.activate(".")

using Plots
using DataFrames
using CSV
using Statistics

# Include our modules
include("../src/RACIPEdata.jl")
using .RACIPEdata

include("../src/ODEgenerator.jl")
using .ODEgenerator

# ============================================================
# CONFIGURATION
# ============================================================

# File paths
DATA_DIR = "../data"
PRS_FILE = joinpath(DATA_DIR, "TS.prs")
TOPO_FILE = joinpath(DATA_DIR, "TS.topo")
SOLUTION_FILE = joinpath(DATA_DIR, "TS_solution.dat")
PARAMETER_FILE = joinpath(DATA_DIR, "TS_parameters.dat")

# Output paths
OUTPUT_DIR = "../figures"
ODE_OUTPUT = "../src/TS_ode.jl"

# ============================================================
# TASK 1: Calculate mean expression across parameters
# ============================================================

println("="^60)
println("TASK 1: Loading RACIPE data and calculating mean expression")
println("="^60)

# Read files
println("\nReading parameter ranges...")
prs = read_prs(PRS_FILE)
println("  Found $(length(prs.names)) parameters")

println("\nReading topology...")
topo = read_topo(TOPO_FILE)
println("  Found $(length(topo.sources)) interactions")
println("  Nodes: $(get_all_nodes(topo))")

println("\nReading solutions...")
solutions = read_solutions(SOLUTION_FILE, prs)
println("  Found $(nrow(solutions.data)) states")
println("  Nodes: $(solutions.node_names)")

println("\nReading parameters...")
params = read_parameters(PARAMETER_FILE, prs)
println("  Found $(nrow(params.data)) parameter sets")

# Calculate overall mean expression
println("\nCalculating mean expression across all parameters...")
mean_expr = get_mean_expression(solutions, weight_by_frequency=true)
println(mean_expr)

# Calculate mean per parameter
println("\nCalculating mean expression per parameter set...")
mean_per_param = get_mean_expression_per_parameter(solutions)
println("First 5 parameter sets:")
println(first(mean_per_param, 5))

# Save results
CSV.write(joinpath(OUTPUT_DIR, "mean_expression_overall.csv"), mean_expr)
CSV.write(joinpath(OUTPUT_DIR, "mean_expression_per_param.csv"), mean_per_param)
println("\nResults saved to $OUTPUT_DIR")

# ============================================================
# TASK 2: Generate ODE system from topology
# ============================================================

println("\n" * "="^60)
println("TASK 2: Generating ODE system from topology")
println("="^60)

generate_ode_function(TOPO_FILE, PRS_FILE, ODE_OUTPUT)
println("\nODE system generated successfully!")
println("You can now include it with: include(\"$ODE_OUTPUT\")")

# ============================================================
# TASK 3: Filter parameters based on criteria
# ============================================================

println("\n" * "="^60)
println("TASK 3: Filtering parameters")
println("="^60)

# Example 1: Only bistable parameter sets (2 steady states)
println("\nFilter 1: Bistable parameters (NumStates == 2)")
bistable_params, bistable_solutions = filter_parameters(
    params, solutions,
    num_states=2
)

mean_bistable = get_mean_expression(bistable_solutions, weight_by_frequency=true)
println("\nMean expression for bistable parameters:")
println(mean_bistable)

# Example 2: Parameters with high production/degradation ratio for node A
println("\nFilter 2: High Prod/Deg ratio for A (>= 50)")
high_ratio_params, high_ratio_solutions = filter_parameters(
    params, solutions,
    prod_deg_ratio=Dict("A" => 50.0)
)

# Example 3: Combine multiple criteria
println("\nFilter 3: Bistable AND high Prod/Deg ratio for A")
combined_params, combined_solutions = filter_parameters(
    params, solutions,
    num_states=2,
    prod_deg_ratio=Dict("A" => 50.0)
)

# Example 4: Custom filter - strong inhibition
println("\nFilter 4: Custom filter - strong inhibition (Inh < 0.02)")
custom_params, custom_solutions = filter_parameters(
    params, solutions,
    custom_filter = row -> begin
        # Check if inhibition parameters are strong (low fold-change)
        inh_ba = row[Symbol("Inh_of_BToA")]
        inh_ab = row[Symbol("Inh_of_AToB")]
        return (inh_ba < 0.02) && (inh_ab < 0.02)
    end
)

# Example 5: Range of steady states
println("\nFilter 5: 1-3 steady states")
range_params, range_solutions = filter_parameters(
    params, solutions,
    num_states_range=(1, 3)
)

# ============================================================
# TASK 4: Visualizations
# ============================================================

println("\n" * "="^60)
println("TASK 4: Creating visualizations")
println("="^60)

# Plot 1: Distribution of steady state numbers
p1 = histogram(params.data.NumStates,
              xlabel="Number of Steady States",
              ylabel="Count",
              title="Distribution of Steady State Numbers",
              legend=false,
              bins=maximum(params.data.NumStates))
savefig(p1, joinpath(OUTPUT_DIR, "num_states_distribution.png"))
println("  Saved: num_states_distribution.png")

# Plot 2: Mean expression comparison
p2 = bar(mean_expr.Node, mean_expr.MeanExpression,
        xlabel="Node",
        ylabel="Mean Log2 Expression",
        title="Mean Expression Across All Parameters",
        legend=false)
savefig(p2, joinpath(OUTPUT_DIR, "mean_expression_barplot.png"))
println("  Saved: mean_expression_barplot.png")

# Plot 3: Expression comparison for different filters
mean_all = get_mean_expression(solutions).MeanExpression
mean_bis = get_mean_expression(bistable_solutions).MeanExpression

p3 = groupedbar([mean_all mean_bis],
               label=["All" "Bistable"],
               xlabel="Node",
               ylabel="Mean Log2 Expression",
               title="Expression: All vs Bistable Parameters",
               xticks=(1:length(solutions.node_names), solutions.node_names))
savefig(p3, joinpath(OUTPUT_DIR, "expression_comparison.png"))
println("  Saved: expression_comparison.png")

# Plot 4: Production vs Degradation scatter for node A
p4 = scatter(params.data[!, Symbol("Prod_of_A")],
            params.data[!, Symbol("Deg_of_A")],
            xlabel="Production of A",
            ylabel="Degradation of A",
            title="Production vs Degradation for Node A",
            legend=false,
            alpha=0.5)
savefig(p4, joinpath(OUTPUT_DIR, "prod_vs_deg_A.png"))
println("  Saved: prod_vs_deg_A.png")

# Plot 5: Fold-change parameters distribution
inh_ba = params.data[!, Symbol("Inh_of_BToA")]
inh_ab = params.data[!, Symbol("Inh_of_AToB")]

p5 = scatter(inh_ba, inh_ab,
            xlabel="Inhibition B→A (fold-change)",
            ylabel="Inhibition A→B (fold-change)",
            title="Inhibition Strengths",
            legend=false,
            alpha=0.5,
            xscale=:log10,
            yscale=:log10)
savefig(p5, joinpath(OUTPUT_DIR, "inhibition_strengths.png"))
println("  Saved: inhibition_strengths.png")

println("\n" * "="^60)
println("Analysis complete!")
println("="^60)
println("Check the following directories:")
println("  Figures: $OUTPUT_DIR")
println("  ODE file: $ODE_OUTPUT")
