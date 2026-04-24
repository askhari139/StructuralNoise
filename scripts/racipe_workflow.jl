"""
Complete workflow: From topology to analysis
Demonstrates the full pipeline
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
using DataFrames
using CSV

"""
    complete_workflow(topo_file; num_paras=10000, analysis_type=:basic)

Complete pipeline from topology to analysis

analysis_type options:
  :basic - Basic statistics and plots
  :bistable - Focus on bistable dynamics
  :full - Comprehensive analysis
"""
function complete_workflow(topo_file::String; 
                          num_paras::Int=10000,
                          threads::Int=4,
                          analysis_type::Symbol=:basic)
    
    println("\n" * "╔" * "═"^68 * "╗")
    println("║" * " "^20 * "RACIPE WORKFLOW" * " "^33 * "║")
    println("╚" * "═"^68 * "╝")
    
    base_name = replace(basename(topo_file), r"\.topo$" => "")
    
    # ==================== RUN RACIPE ====================
    println("\n📊 Running RACIPE...")
    prs_file, sol_file, param_file = run_racipe(
        topo_file, 
        num_paras=num_paras,
        threads=threads,
        keep_only_essentials=true
    )
    
    # ==================== LOAD DATA ====================
    println("\n📂 Loading data...")
    prs = read_prs(prs_file)
    topo = read_topo(topo_file)
    solutions = read_solutions(sol_file, prs)
    params = read_parameters(param_file, prs)
    
    # ==================== GENERATE ODE ====================
    println("\n🔧 Generating ODE system...")
    ode_file = "src/$(base_name)_ode.jl"
    generate_ode_function(topo_file, prs_file, ode_file)
    
    # ==================== ANALYSIS ====================
    println("\n📈 Analyzing results...")
    
    mkpath("figures")
    mkpath("results")
    
    # Basic statistics
    mean_expr = get_mean_expression(solutions, weight_by_frequency=true)
    mean_per_param = get_mean_expression_per_parameter(solutions)
    
    # Save statistics
    CSV.write("results/$(base_name)_mean_expression.csv", mean_expr)
    CSV.write("results/$(base_name)_mean_per_param.csv", mean_per_param)
    
    println("\n📊 Summary Statistics:")
    println("  Nodes: $(length(solutions.node_names))")
    println("  Edges: $(length(topo.sources))")
    println("  Parameter sets: $(nrow(params.data))")
    
    state_dist = combine(groupby(params.data, :NumStates), nrow => :Count)
    println("\n  Steady state distribution:")
    for row in eachrow(state_dist)
        pct = round(100 * row.Count / sum(state_dist.Count), digits=1)
        println("    $(row.NumStates) states: $(row.Count) ($(pct)%)")
    end
    
    # ==================== PLOTTING ====================
    println("\n🎨 Creating visualizations...")
    
    # Always create: state distribution
    p1 = histogram(params.data.NumStates,
                  xlabel="Number of Steady States",
                  ylabel="Count",
                  title="Steady State Distribution",
                  legend=false,
                  bins=1:maximum(params.data.NumStates)+1)
    savefig(p1, "figures/$(base_name)_states.png")
    
    # Always create: mean expression
    p2 = bar(mean_expr.Node, mean_expr.MeanExpression,
            xlabel="Node",
            ylabel="Mean Log2 Expression",
            title="Mean Expression Across Parameters",
            legend=false)
    savefig(p2, "figures/$(base_name)_expression.png")
    
    if analysis_type == :bistable || analysis_type == :full
        # Bistable analysis
        println("\n  📌 Bistable parameter analysis...")
        bistable_params, bistable_sol = filter_parameters(
            params, solutions, num_states=2
        )
        
        if nrow(bistable_params.data) > 0
            mean_bistable = get_mean_expression(bistable_sol)
            
            # Compare bistable vs all
            p3 = groupedbar([mean_expr.MeanExpression mean_bistable.MeanExpression],
                           label=["All" "Bistable"],
                           xlabel="Node",
                           ylabel="Mean Expression",
                           title="Bistable vs All Parameters",
                           xticks=(1:length(mean_expr.Node), mean_expr.Node))
            savefig(p3, "figures/$(base_name)_bistable_comparison.png")
            
            println("    Found $(nrow(bistable_params.data)) bistable parameter sets")
        else
            println("    No bistable parameters found")
        end
    end
    
    if analysis_type == :full
        # Full analysis - more plots
        println("\n  📌 Full parameter space analysis...")
        
        # Parameter correlations (for 2-node systems)
        if length(solutions.node_names) == 2
            node_A, node_B = solutions.node_names
            
            p4 = scatter(mean_per_param[!, Symbol(node_A)],
                        mean_per_param[!, Symbol(node_B)],
                        zcolor=params.data.NumStates,
                        xlabel="$node_A expression (log2)",
                        ylabel="$node_B expression (log2)",
                        title="Parameter Space",
                        colorbar_title="# States",
                        alpha=0.6,
                        markersize=3)
            savefig(p4, "figures/$(base_name)_param_space.png")
        end
        
        # Production vs degradation
        for node in solutions.node_names
            if hasproperty(params.data, Symbol("Prod_of_$node"))
                p_node = scatter(
                    params.data[!, Symbol("Prod_of_$node")],
                    params.data[!, Symbol("Deg_of_$node")],
                    zcolor=params.data.NumStates,
                    xlabel="Production of $node",
                    ylabel="Degradation of $node",
                    title="$node: Production vs Degradation",
                    colorbar_title="# States",
                    alpha=0.5,
                    markersize=2
                )
                savefig(p_node, "figures/$(base_name)_$(node)_prod_deg.png")
            end
        end
    end
    
    # ==================== SUMMARY ====================
    println("\n" * "╔" * "═"^68 * "╗")
    println("║" * " "^23 * "✅ COMPLETE!" * " "^34 * "║")
    println("╚" * "═"^68 * "╝")
    
    println("\n📁 Output files:")
    println("  📊 Data:")
    println("    • $prs_file")
    println("    • $sol_file")
    println("    • $param_file")
    println("\n  🔧 Code:")
    println("    • $ode_file")
    println("\n  📈 Results:")
    println("    • results/$(base_name)_*.csv")
    println("\n  🎨 Figures:")
    for file in readdir("figures")
        if startswith(file, base_name)
            println("    • figures/$file")
        end
    end
    
    return (
        prs=prs,
        topo=topo,
        solutions=solutions,
        params=params,
        files=(prs=prs_file, sol=sol_file, param=param_file, ode=ode_file)
    )
end

# Command line interface
if !isempty(ARGS)
    topo_file = ARGS[1]
    
    # Parse options
    num_paras = 10000
    threads = 4
    analysis_type = :basic
    
    i = 2
    while i <= length(ARGS)
        if ARGS[i] == "--num_paras" && i+1 <= length(ARGS)
            num_paras = parse(Int, ARGS[i+1])
            i += 1
        elseif ARGS[i] == "--threads" && i+1 <= length(ARGS)
            threads = parse(Int, ARGS[i+1])
            i += 1
        elseif ARGS[i] == "--bistable"
            analysis_type = :bistable
        elseif ARGS[i] == "--full"
            analysis_type = :full
        end
        i += 1
    end
    
    complete_workflow(topo_file, 
                     num_paras=num_paras, 
                     threads=threads,
                     analysis_type=analysis_type)
end
