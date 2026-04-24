"""
Quick interactive script to run RACIPE and analyze results
"""

using Pkg
Pkg.activate(".")

include("../src/RACIPErunner.jl")
using .RACIPErunner

include("../src/RACIPEdata.jl")
using .RACIPEdata

include("../src/ODEgenerator.jl")
using .ODEgenerator

using Plots
using Statistics
using DataFrames

"""
    quick_racipe_analysis(topo_file; num_paras=10000, threads=4)

Run RACIPE and immediately analyze results
"""
function quick_racipe_analysis(topo_file::String; 
                               num_paras::Int=10000, 
                               threads::Int=4,
                               force::Bool=false)
    
    # Run RACIPE
    println("\n" * "="^70)
    println("STEP 1: Running RACIPE")
    println("="^70)
    prs_file, solution_file, parameters_file = run_racipe(
        topo_file, 
        num_paras=num_paras, 
        threads=threads,
        keep_only_essentials=true,
        force=force
    )
    
    # Load results
    println("\n" * "="^70)
    println("STEP 2: Loading and analyzing results")
    println("="^70)
    
    prs = read_prs(prs_file)
    topo = read_topo(topo_file)
    solutions = read_solutions(solution_file, prs)
    params = read_parameters(parameters_file, prs)
    
    println("\nNetwork summary:")
    println("  Nodes: $(solutions.node_names)")
    println("  Edges: $(length(topo.sources))")
    println("  Parameter sets: $(size(params.data, 1))")
    println("  Total states: $(size(solutions.data, 1))")
    
    # Calculate statistics
    println("\n" * "="^70)
    println("STEP 3: Calculating statistics")
    println("="^70)
    
    # Mean expression
    mean_expr = get_mean_expression(solutions, weight_by_frequency=true)
    println("\nMean expression across all parameters:")
    println(mean_expr)
    
    # Distribution of steady states
    println("\nSteady state distribution:")
    state_counts = combine(groupby(params.data, :NumStates), nrow => :count)
    println(state_counts)
    
    # Generate ODE system
    println("\n" * "="^70)
    println("STEP 4: Generating ODE system")
    println("="^70)
    
    base_name = replace(basename(topo_file), r"\.topo$" => "")
    ode_file = "../src/$(base_name)_ode.jl"
    generate_ode_function(topo_file, prs_file, ode_file)
    
    # Create visualizations
    println("\n" * "="^70)
    println("STEP 5: Creating visualizations")
    println("="^70)
    
    mkpath("figures")
    
    # Plot 1: Steady state distribution
    p1 = histogram(params.data.NumStates,
                  xlabel="Number of Steady States",
                  ylabel="Count",
                  title="$base_name: Steady State Distribution",
                  legend=false,
                  bins=maximum(params.data.NumStates))
    savefig(p1, "figures/$(base_name)_state_distribution.png")
    println("  ✓ Saved: figures/$(base_name)_state_distribution.png")
    
    # Plot 2: Mean expression
    p2 = bar(mean_expr.Node, mean_expr.MeanExpression,
            xlabel="Node",
            ylabel="Mean Log2 Expression",
            title="$base_name: Mean Expression",
            legend=false,
            rotation=45)
    savefig(p2, "figures/$(base_name)_mean_expression.png")
    println("  ✓ Saved: figures/$(base_name)_mean_expression.png")
    
    # Plot 3: Parameter space (if 2 nodes)
    if length(solutions.node_names) == 2
        node_A, node_B = solutions.node_names
        mean_per_param = get_mean_expression_per_parameter(solutions)
        
        p3 = scatter(mean_per_param[!, Symbol(node_A)],
                    mean_per_param[!, Symbol(node_B)],
                    xlabel="$node_A (log2)",
                    ylabel="$node_B (log2)",
                    title="$base_name: Expression Space",
                    color=params.data.NumStates,
                    colorbar_title="# States",
                    alpha=0.5,
                    legend=false)
        savefig(p3, "figures/$(base_name)_expression_space.png")
        println("  ✓ Saved: figures/$(base_name)_expression_space.png")
    end
    
    println("\n" * "="^70)
    println("COMPLETE!")
    println("="^70)
    println("\nFiles created:")
    println("  Data files: $prs_file, $solution_file, $parameters_file")
    println("  ODE system: $ode_file")
    println("  Figures: figures/$(base_name)_*.png")
    
    return (prs=prs, topo=topo, solutions=solutions, params=params)
end

# If run as script with arguments
if !isempty(ARGS)
    topo_file = ARGS[1]
    
    # Parse optional arguments
    num_paras = 10000
    threads = 4
    
    for i in 2:length(ARGS)
        if ARGS[i] == "--num_paras" && i+1 <= length(ARGS)
            num_paras = parse(Int, ARGS[i+1])
        elseif ARGS[i] == "--threads" && i+1 <= length(ARGS)
            threads = parse(Int, ARGS[i+1])
        end
    end
    
    quick_racipe_analysis(topo_file, num_paras=num_paras, threads=threads)
end
