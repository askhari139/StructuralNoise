"""
Example usage of RACIPE analysis tools
"""

using Pkg
Pkg.activate(".")

include("../src/RACIPEdata.jl")
using .RACIPEdata

include("../src/ODEgenerator.jl")
using .ODEgenerator

# ============================================================
# Example 1: Basic data loading
# ============================================================

println("Example 1: Loading RACIPE data")
println("-"^50)

prs = read_prs("../data/TS.prs")
topo = read_topo("../data/TS.topo")
solutions = read_solutions("../data/TS_solution.dat", prs)
params = read_parameters("../data/TS_parameters.dat", prs)

println("Loaded successfully!")
println("  Nodes: $(solutions.node_names)")
println("  Parameters: $(nrow(params.data))")
println("  Total states: $(nrow(solutions.data))")

# ============================================================
# Example 2: Calculate statistics
# ============================================================

println("\n\nExample 2: Calculate mean expression")
println("-"^50)

# Overall mean
mean_all = get_mean_expression(solutions, weight_by_frequency=true)
println("\nWeighted mean expression:")
println(mean_all)

# Per parameter
mean_per_param = get_mean_expression_per_parameter(solutions)
println("\nMean for first 3 parameter sets:")
println(first(mean_per_param, 3))

# ============================================================
# Example 3: Filter by steady state number
# ============================================================

println("\n\nExample 3: Filter by steady state number")
println("-"^50)

# Get only monostable
mono_params, mono_sol = filter_parameters(params, solutions, num_states=1)
println("Monostable: $(nrow(mono_params.data)) parameters")

# Get only bistable
bi_params, bi_sol = filter_parameters(params, solutions, num_states=2)
println("Bistable: $(nrow(bi_params.data)) parameters")

# Get tristable
tri_params, tri_sol = filter_parameters(params, solutions, num_states=3)
println("Tristable: $(nrow(tri_params.data)) parameters")

# ============================================================
# Example 4: Filter by parameter ratios
# ============================================================

println("\n\nExample 4: Filter by production/degradation ratio")
println("-"^50)

# Node A has high production relative to degradation
high_A_params, high_A_sol = filter_parameters(
    params, solutions,
    prod_deg_ratio=Dict("A" => 100.0)
)

println("Parameters with Prod_A/Deg_A >= 100: $(nrow(high_A_params.data))")

# Both nodes high
both_high_params, both_high_sol = filter_parameters(
    params, solutions,
    prod_deg_ratio=Dict("A" => 50.0, "B" => 50.0)
)

println("Parameters with both high: $(nrow(both_high_params.data))")

# ============================================================
# Example 5: Custom filters
# ============================================================

println("\n\nExample 5: Custom filter functions")
println("-"^50)

# Example: Strong mutual inhibition
strong_inh_params, strong_inh_sol = filter_parameters(
    params, solutions,
    custom_filter = row -> begin
        inh_ba = row[Symbol("Inh_of_BToA")]
        inh_ab = row[Symbol("Inh_of_AToB")]
        # Fold-change < 0.05 means strong inhibition
        return (inh_ba < 0.05) && (inh_ab < 0.05)
    end
)

println("Strong mutual inhibition: $(nrow(strong_inh_params.data))")

# Example: Asymmetric inhibition
asym_params, asym_sol = filter_parameters(
    params, solutions,
    custom_filter = row -> begin
        inh_ba = row[Symbol("Inh_of_BToA")]
        inh_ab = row[Symbol("Inh_of_AToB")]
        # One strong, one weak
        return ((inh_ba < 0.05) && (inh_ab > 0.5)) ||
               ((inh_ab < 0.05) && (inh_ba > 0.5))
    end
)

println("Asymmetric inhibition: $(nrow(asym_params.data))")

# Example: High Hill coefficients
high_hill_params, high_hill_sol = filter_parameters(
    params, solutions,
    custom_filter = row -> begin
        num_ba = row[Symbol("Num_of_BToA")]
        num_ab = row[Symbol("Num_of_AToB")]
        return (num_ba >= 5) && (num_ab >= 5)
    end
)

println("High Hill coefficients: $(nrow(high_hill_params.data))")

# ============================================================
# Example 6: Combining multiple criteria
# ============================================================

println("\n\nExample 6: Combine multiple criteria")
println("-"^50)

# Bistable + strong inhibition + high production for A
complex_params, complex_sol = filter_parameters(
    params, solutions,
    num_states=2,
    prod_deg_ratio=Dict("A" => 50.0),
    custom_filter = row -> begin
        inh_ba = row[Symbol("Inh_of_BToA")]
        inh_ab = row[Symbol("Inh_of_AToB")]
        return (inh_ba < 0.05) && (inh_ab < 0.05)
    end
)

println("Bistable + strong inhibition + high Prod_A: $(nrow(complex_params.data))")

# ============================================================
# Example 7: Generate ODE system
# ============================================================

println("\n\nExample 7: Generate ODE system")
println("-"^50)

# Generate ODE system and save to file
generate_ode_function("../data/TS.topo", "../data/TS.prs", "../src/TS_ode_example.jl")

println("\nNow you can use it:")
println("  include(\"../src/TS_ode_example.jl\")")
println("  # Then simulate with your parameter values")

println("\n\nAll examples completed!")
