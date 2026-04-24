using StatsBase

# """
# Comprehensive stochastic analysis with aggregated statistics
# Analyzes multiple parameters and creates summary plots
# """
# sourceDir = "/scratch/a.hari/RACIPEdata/"
sourceDir = "/Users/kishorehari/Desktop/PostDoc/Abhay_Lakshmi/RACIPEdata/"
include(sourceDir*"scripts/stochastic_setup.jl")
include(sourceDir*"scripts/parse_args.jl")
include(sourceDir*"scripts/parallel_run_utils.jl") 
# ============================================================
# CONFIGURATION
# ============================================================
cd("data")
fileList = readdir()
topoFiles = String[]
for i in fileList
	if endswith(i, "topo")
		push!(topoFiles, i)
	end
end
topoFiles = ["TS.topo"]
for topoFile in topoFiles
    net = replace(topoFile, ".topo" => "")
    prs_file, sol_file, param_file = run_racipe(
        topoFile, 
        num_paras=10000,
        threads=threads,
        keep_only_essentials=true
    )
end
cd("..")
# topoFiles = ["TS"]
args = parse_named_args(defaults=Dict(
    "noise-mode" => "Additive",
    "param-type" => "FoldChange",
    "run-mode" => "serial",
    "num-sims" => "25",
    "noise-levels" => "0.0,0.001,0.005,0.01,0.05,0.1",
    "saveat" => "1.0",
    "max-params" => "10",
    "num-threads" => "100",
    "param-id" => "0",
    "stability-class" => "TTFF"
))

# Parse with types
NOISE_MODE = get_arg(args, "noise-mode", "Additive")
PARAM_TYPE = get_arg(args, "param-type", "FoldChange", type=Symbol)
RUN_MODE = get_arg(args, "run-mode", "serial")
NUM_SIMS = get_arg(args, "num-sims", 25, type=Int)
NOISE_LEVELS = get_arg(args, "noise-levels", [0.0, 0.001, 0.005, 0.01, 0.05, 0.1], type=Vector{Float64})
SAVEAT = get_arg(args, "saveat", 1.0, type=Float64)
MAX_PARAMS_PER_TYPE = get_arg(args, "max-params", 10, type=Int)
NUM_THREADS = get_arg(args, "num-threads", 4, type=Int)
SINGLE_PARAM_ID = get_arg(args, "param-id", 0, type = Int)
STABILITY_CLASS = get_arg(args, "stability-class", [true, true, false, false], type = Vector{Bool})
TSPAN = (0.0, 1000.0)
nsMod = log2.(0.0001 .+ NOISE_LEVELS) .- minimum(log2.(0.0001 .+ NOISE_LEVELS))
stability_cats = ["monostable", "bistable", "tristable", "tetrastable"]
param_req = Dict(stability_cats .=> STABILITY_CLASS)
mkpath(NOISE_MODE)
cd(NOISE_MODE)

par = PARAM_TYPE

using Dates
using Printf

"""
    log_parameter_analysis(param_id, param_type, elapsed_time, success, logfile)

Log parameter analysis details to file
"""
function log_parameter_analysis(param_id::Int, param_type::String, 
                                elapsed_time::Float64, success::Bool,
                                logfile::String="analysis_log.txt";
                                error_msg::String="")
    
    timestamp = Dates.format(now(), "yyyy-mm-dd HH:MM:SS")
    status = success ? "SUCCESS" : "FAILED"
    
    # Format elapsed time
    if elapsed_time < 60
        time_str = @sprintf("%.2f seconds", elapsed_time)
    elseif elapsed_time < 3600
        time_str = @sprintf("%.2f minutes", elapsed_time / 60)
    else
        time_str = @sprintf("%.2f hours", elapsed_time / 3600)
    end
    
    # Create log entry
    log_entry = """
    [$timestamp] Parameter $param_id ($param_type)
      Status: $status
      Time: $time_str
    """
    
    if !success && !isempty(error_msg)
        log_entry *= "  Error: $error_msg\n"
    end
    
    log_entry *= "\n"
    
    # Append to log file (thread-safe with lock)
    open(logfile, "a") do io
        write(io, log_entry)
    end
    
    # Also print to console
    println(log_entry)
end

function has_slurm()
    try
        run(pipeline(`which sbatch`, stdout=devnull, stderr=devnull))
        return true
    catch
        return false
    end
end

HAS_SLURM = has_slurm()

for topoFile in topoFiles
    net = replace(topoFile, ".topo" => "")
    mkpath(net)
    cd(net)
    for dir in ["figures", "results", "figures/individual", "figures/summary"]
        mkpath(dir)
    end
    PRS_FILE = sourceDir*"data/"*net*".prs"
    TOPO_FILE = sourceDir*"data/"*net*".topo"
    PARAMETERS_FILE = sourceDir*"data/"*net*"_parameters.dat"
    SOLUTIONS_FILE = sourceDir*"data/"*net*"_solution.dat"
    ODE_FILE = sourceDir*"src/"*net*"_ode.jl"
    generate_ode_function(TOPO_FILE, PRS_FILE, ODE_FILE)

    # ============================================================
    # LOAD DATA
    # ============================================================

    println("="^70)
    println("COMPREHENSIVE STOCHASTIC ANALYSIS")
    println("="^70)

    println("\nLoading RACIPE data...")
    prs = read_prs(PRS_FILE)
    topo = read_topo(TOPO_FILE)
    params_data = read_parameters(PARAMETERS_FILE, prs)
    solutions_data = read_solutions(SOLUTIONS_FILE, prs)

    include("$ODE_FILE")

    println("  Nodes: $NODE_NAMES")
    println("  Total parameter sets: $(nrow(params_data.data))")
    # racipe_threshold = [15.5, 17.0]

    lambda_indices, max_lambdas, min_lambdas = get_lambda_indices_from_topology(prs.names; param_type = par)

      # For weighted sampling

    # ============================================================
    # INTELLIGENT PARAMETER SELECTION
    # ============================================================

    println("\n" * "="^70)
    println("IDENTIFYING ATTRACTORS AND SAMPLING PARAMETERS")
    println("="^70)

    # Calculate thresholds from mean expression
    racipe_means = get_mean_expression(solutions_data, weight_by_frequency=true)
    racipe_thresholds = [first(racipe_means[racipe_means.Node .== node, :MeanExpression]) 
                        for node in NODE_NAMES]

    println("\nThresholds for discretization:")
    for (i, node) in enumerate(NODE_NAMES)
        println("  $node: $(round(racipe_thresholds[i], digits=3))")
    end

    # Identify attractors
    println("\nIdentifying attractor structures...")
    attractors = identify_attractors(solutions_data; thresholds = racipe_thresholds)
    # print(keys(attractors))
    println("Found $(length(attractors)) unique attractor structures")

    # Classify by stability
    classified = classify_attractors_by_stability(attractors)
    # print(classified)
    param_requirement = Dict(
        cls => requested && haskey(classified, cls)
        for (cls, requested) in param_req
    )

    println("\nAttractor classification:")
    for (class, attractor_list) in collect(classified)
        total_params = sum(length(a[2]["param_ids"]) for a in attractor_list)
        println("  $class: $total_params parameters in $(length(attractor_list)) attractor(s)")
    end

    # Sample parameters intelligently
    println("\n" * "="^70)
    println("SAMPLING PARAMETERS (balanced & frequent attractors)")
    println("="^70)

    param_types = Dict{Int, String}()
    all_param_ids = Int[]
    analyzeParams = Vector{Vector{Int}}()
    for stability_class in stability_cats
        if haskey(classified, stability_class) && param_requirement[stability_class]
            # Sample balanced, frequent parameters
            sampled = sample_balanced_parameters(
                attractors,
                stability_class,
                MAX_PARAMS_PER_TYPE,
                weight_by_frequency=true,
                prefer_balanced=true
            )
	    push!(analyzeParams, sampled)
            
            println("\n$stability_class: Sampled $(length(sampled)) parameters")
            
            # Store
            for param_id in sampled
                param_types[param_id] = stability_class
            end
            append!(all_param_ids, sampled)
	else
	    push!(analyzeParams, Int[])
	end
    end

    println("\nTotal parameters selected: $(length(all_param_ids))")


    # ============================================================
    # CLUSTER PARALLELIZATION STRATEGY
    # ============================================================

    # # Check if we're in cluster mode or local mode
    # USE_CLUSTER = get(ENV, "USE_CLUSTER", "false") == "true"
    # SINGLE_PARAM_MODE = length(ARGS) > 3  # If 4th argument exists, it's a param_id

    if RUN_MODE == "single"
        # Running a single parameter (submitted by cluster)
        SINGLE_PARAM_ID = if SINGLE_PARAM_ID == 0 rand(all_param_ids) else SINGLE_PARAM_ID end
        println("="^70)
        println("SINGLE PARAMETER MODE")
        println("Processing parameter: $SINGLE_PARAM_ID")
        println("="^70)
        
        # Filter to just this parameter
        all_param_ids = [SINGLE_PARAM_ID]
        
    elseif RUN_MODE == "parallel"
        # Submit cluster jobs for all parameters
        println("="^70)
        println("PARALLEL PROCESSING MODE")
        println("="^70)

        println("Submitting $(length(all_param_ids)) separate jobs to $(NUM_THREADS) threads")
        
        # Create logs directory
        
        
        # Submit each parameter as a separate job
        if HAS_SLURM
            submit_slurm_job_array(all_param_ids, NOISE_MODE, PARAM_TYPE, NUM_SIMS, NOISE_LEVELS, STABILITY_CLASS, "cluster_log")
        else
            nThread_max = Sys.CPU_THREADS
            NUM_THREADS = min(NUM_THREADS, nThread_max)
            run_parallel_shell(all_param_ids, NOISE_MODE, PARAM_TYPE, NUM_SIMS, NOISE_LEVELS, STABILITY_CLASS; log_dir = "cluster_log", max_parallel = NUM_THREADS)
        end
        # Exit - don't run analysis here
        exit(0)
        
    else
        # Local serial mode - run all parameters one by one
        println("="^70)
        println("LOCAL SERIAL MODE")
        println("="^70)
        println("Processing $(length(all_param_ids)) parameters serially...")
        println("(Set USE_CLUSTER=true to use cluster parallelization)")
    end

    # ============================================================
    # DATA STORAGE FOR ALL PARAMETERS
    # ============================================================

    # Master DataFrame to store all results
    all_results_df = DataFrame(
        ParamID = Int[],
        ParamType = String[],
        NoiseLevel = Float64[],
        State = String[],
        MRT = Float64[],
        RelativeMRT = Float64[],  # MRT / MRT_deterministic
        MeanSwitches = Float64[],
        StdSwitches = Float64[]
    )
    
    results_per_thread = [DataFrame(
        ParamID = Int[],
        ParamType = String[],
        NoiseLevel = Float64[],
        State = String[],
        MRT = Float64[],
        RelativeMRT = Float64[],
        MeanSwitches = Float64[],
        StdSwitches = Float64[]
    ) for _ in 1:Threads.nthreads()]


    # ============================================================
    # ANALYZE EACH PARAMETER
    # ============================================================

    println("\n" * "="^70)
    println("RUNNING STOCHASTIC SIMULATIONS")
    println("="^70)
    logfile = "analysis_log.txt"
    open(logfile, "w") do io
        write(io, "="^70 * "\n")
        write(io, "STOCHASTIC ANALYSIS LOG\n")
        write(io, "Started: $(Dates.format(now(), "yyyy-mm-dd HH:MM:SS"))\n")
        write(io, "Network: $net\n")
        write(io, "="^70 * "\n\n")
    end
    
    for idx in eachindex(all_param_ids)
        thread_id = Threads.threadid()
        param_id = all_param_ids[idx]
        param_type = param_types[param_id]
        # thread_id = Threads.threadid()
        # println("\n[$idx/$(length(all_param_ids))] Parameter $param_id ($param_type)")
        # println("-"^70)
        start_time = time()
        # Get parameter vector
        param_row = params_data.data[params_data.data.ParamID .== param_id, :]
        param_vector = [param_row[1, Symbol(name)] for name in prs.names]
        
        # Get RACIPE initial conditions
        sol_rows = solutions_data.data[solutions_data.data.ParamID .== param_id, :]
        u0List = Vector{Vector{Float64}}()
        for row in eachrow(sol_rows)
            u0 = [2^row[Symbol(node)] for node in NODE_NAMES]
            push!(u0List, u0)
        end
        NUM_SIMS = 25*size(sol_rows,1)
        success = false
        error_msg = ""

        # Run analysis
        try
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
                max_lambdas=max_lambdas,
                min_lambdas=min_lambdas,
                noise_mode=NOISE_MODE,
                saveat=1.0
            )
            
            # Get deterministic MRTs (sigma=0.0) for normalization
            deterministic_mrt = aggregate_mrt(all_results[0.0])
            
            # Extract and store results
            for sigma in NOISE_LEVELS
                results = all_results[sigma]
                mean_mrt = aggregate_mrt(results)
                switches = [r.switches for r in results]
                
                for (state, mrt) in mean_mrt
                    # Calculate relative MRT
                    det_mrt = get(deterministic_mrt, state, 0.0)
                    rel_mrt = (mrt + 0.001)/(det_mrt + 0.001)
                    
                    push!(results_per_thread[thread_id], (
                        ParamID = param_id,
                        ParamType = param_type,
                        NoiseLevel = sigma,
                        State = string(state),
                        MRT = mrt,
                        RelativeMRT = rel_mrt,
                        MeanSwitches = mean(switches),
                        StdSwitches = std(switches)
                    ))
                end
            end
            
            # Save individual parameter results
            # CSV.write("results/param$(param_id)_results.csv", summary_df)
            
            # Create individual plots (saved, not displayed)
            # p_mrt = plot_mrt_comparison(all_results, NODE_NAMES)
            # plot!(p_mrt, title="Param $param_id: MRT vs Noise",
            #     xlims=(minimum(NOISE_LEVELS[NOISE_LEVELS .> 0])*0.5, maximum(NOISE_LEVELS)*2))
            # savefig(p_mrt, "figures/individual/param$(param_id)_mrt.png")
            
            # p_switch = plot_switches_vs_noise(all_results)
            # plot!(p_switch, title="Param $param_id: Switches vs Noise",
            #     xlims=(minimum(NOISE_LEVELS[NOISE_LEVELS .> 0])*0.5, maximum(NOISE_LEVELS)*2))
            # savefig(p_switch, "figures/individual/param$(param_id)_switches.png")
            
            # println("  ✓ Complete")
            success = true
        catch e
            @error "Error analyzing parameter $param_id: $e"
            println(stacktrace(catch_backtrace()))
        end
        elapsed_time = time() - start_time  
        log_parameter_analysis(param_id, param_type, elapsed_time, success, 
                          logfile, error_msg=error_msg)
    end
    

    open(logfile, "a") do io
        write(io, "\n" * "="^70 * "\n")
        write(io, "ANALYSIS COMPLETE\n")
        write(io, "Finished: $(Dates.format(now(), "yyyy-mm-dd HH:MM:SS"))\n")
        write(io, "="^70 * "\n")
    end
    all_results_df = vcat(results_per_thread...)

    # Save master results
    CSV.write("results/all_parameters_results.csv", all_results_df)
    println("\n✓ Saved master results: results/all_parameters_results.csv")

    # ============================================================
    # AGGREGATE STATISTICS BY PARAMETER TYPE
    # ============================================================

    println("\n" * "="^70)
    println("CALCULATING AGGREGATE STATISTICS")
    println("="^70)

    # Group by parameter type and noise level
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

    # Save aggregate statistics
    CSV.write("results/aggregate_statistics.csv", aggregate_stats)
    println("✓ Saved aggregate statistics: results/aggregate_statistics.csv")

    # ============================================================
    # AGGREGATE PLOTS
    # ============================================================

    println("\n" * "="^70)
    println("CREATING AGGREGATE PLOTS")
    println("="^70)

    # Helper function to get data for plotting
    function get_plot_data(df, param_type, state)
        subset = df[(df.ParamType .== param_type) .& (df.State .== state), :]
        if nrow(subset) == 0
            return Float64[], Float64[], Float64[]
        end
        return subset.NoiseLevel, subset.MeanRelMRT, subset.StdRelMRT
    end
    function lt(ns)
        return log2.(0.0001 .+ ns) .- minimum(log2.(0.0001 .+ ns))
    end
    # Get all unique states
    all_states = unique(all_results_df.State)
    println("Found states: $all_states")

    # Plot 1: Relative MRT for Monostable parameters
    nonEmpty = Int[]
    category = ["Monostable", "Bistable", "Tristable", "Tetrastable"]
    
    for (i, id) in enumerate(analyzeParams)
        key = category[i]
        if !isempty(id)
            push!(nonEmpty, i)
            p1 = plot(
                xlabel="Noise level (sigma)",
                ylabel="Relative MRT (vs deterministic)",
                title=key*"Parameters: MRT vs Noise",
                # xscale=:log10,
                legend=:best,
                size=(800, 600),
                grid=true,
                minorgrid=true,
                xticks = (nsMod, string.(NOISE_LEVELS))
            )
            # Noise = 
            for state in all_states
                noise, mean_rel_mrt, std_rel_mrt = get_plot_data(aggregate_stats, lowercase(key), state)
                
                if !isempty(noise)
                    # Filter out sigma=0 for log scale
                    # mask = noise .> 0
                    plot!(p1, lt(noise), mean_rel_mrt,
                        ribbon=std_rel_mrt,
                        marker=:circle,
                        linewidth=2,
                        label="State $state",
                        fillalpha=0.3)
                end
            end
            hline!([1.0], linestyle=:dash, color=:black, label="No change", linewidth=1)
            savefig(p1, "figures/summary/"*lowercase(key)*"_relative_mrt.png")
            println("  ✓ Saved: "*lowercase(key)*"_relative_mrt.png")

            mono_switches = aggregate_stats[aggregate_stats.ParamType .== lowercase(key), :]
        
            # Remove duplicates (same switches for all states)
            mono_switches_unique = unique(mono_switches, [:NoiseLevel])
            
            p3 = plot(
                xlabel="Noise level (sigma)",
                ylabel="Mean switching events",
                title=key*" Parameters: Switching Events vs Noise",
                legend=false,
                size=(800, 600),
                grid=true,
                minorgrid=true,
                    xticks = (nsMod, string.(NOISE_LEVELS))
            )
            

            # Extract and filter in one go
            noise = mono_switches_unique.NoiseLevel
            mean_plot = mono_switches_unique.MeanSwitches
            std_plot = mono_switches_unique.StdSwitches
            println(noise)
            println(category[i])
            # Combined mask: positive AND finite

            plot!(p3, lt(noise), mean_plot,
                ribbon=std_plot,
                marker=:circle,
                linewidth=2,
                color=:blue,
                fillalpha=0.3)
            savefig(p3, "figures/summary/"*lowercase(key)*"_switches.png")
            println("  ✓ Saved: "*lowercase(key)*"_switches.png")
        end

        

    end
    colorTuples = [("monostable", :blue, :circle), ("bistable", :red, :square),
        ("tristable", :green, :triangle), ("tetrastable", :violet, :rhombus)]
    colorTuples = colorTuples[nonEmpty]
    category = category[nonEmpty]
    # Plot 5: Combined comparison - Monostable vs Bistable
    println("\nCreating comparison plots...")
    
    # Relative MRT comparison
    p5 = plot(
        xlabel="Noise level (sigma)",
        ylabel="Relative MRT (vs deterministic)",
        title="Comparisions: Dominant State MRT",
        # xscale=:log10,
        legend=:best,
        size=(800, 600),
        grid=true,
        minorgrid=true,
        xticks = (nsMod, string.(NOISE_LEVELS))
    )
    
    # For each type, find the dominant state and plot
    for (param_type, color, marker) in colorTuples
        type_data = aggregate_stats[aggregate_stats.ParamType .== param_type, :]
        
        # Find dominant state at sigma=0 (deterministic)
        det_data = type_data[type_data.NoiseLevel .== 0.0, :]
        if nrow(det_data) > 0
            dominant_state = det_data[argmax(det_data.MeanMRT), :State]
            
            # Plot this state across noise levels (excluding zero)
            state_data = type_data[type_data.State .== dominant_state, :]
            nonzero_mask = state_data.NoiseLevel .> 0
            noise = state_data.NoiseLevel[nonzero_mask]
            mean_mrt = state_data.MeanRelMRT[nonzero_mask]
            std_mrt = state_data.StdRelMRT[nonzero_mask]
            
            if !isempty(noise)
                plot!(p5, noise, mean_mrt,
                    ribbon=std_mrt,
                    marker=marker,
                    linewidth=2,
                    label="$param_type (state $dominant_state)",
                    color=color,
                    fillalpha=0.3,
                    markersize=6)
            end
        end
    end

# Set log scale
    plot!(p5, xscale=:log10, minorgrid=true)
# hline!([1.0], linestyle=:dash, color=:black, label="No change", alpha=0.5)
    # plot!(p5, xticks = (log10.(1 .+ noise), noise))
    hline!([1.0], linestyle=:dash, color=:black, label="No change", alpha=0.5)
    savefig(p5, "figures/summary/comparison_mrt.png")
    println("  ✓ Saved: comparison_mrt.png")
    
    # Switching events comparison
    p6 = plot(
        xlabel="Noise level (sigma)",
        ylabel="Mean switching events",
        title="Comparison: Switching Events",
        legend=:topleft,
        size=(800, 600),
        grid=true,
        minorgrid=true,
        xticks = (nsMod, string.(NOISE_LEVELS))
    )
    
    for (param_type, color, marker) in colorTuples
        type_data = aggregate_stats[aggregate_stats.ParamType .== param_type, :]
        unique_data = unique(type_data, [:NoiseLevel])
        noise = unique_data.NoiseLevel        
        plot!(p6, lt(noise),
            unique_data.MeanSwitches,
            ribbon=unique_data.StdSwitches,
            marker=marker,
            linewidth=2,
            label=param_type,
            color=color,
            fillalpha=0.3)
    end
    # plot!(p6, xticks=(log10.(1 .+ noise), noise))
    savefig(p6, "figures/summary/comparision_switches.png")
    println("  ✓ Saved: comparison_switches.png")
    

    # Plot 6: All parameters, all states, relative MRT
    println("\nCreating comprehensive overview plots...")

    p7 = plot(
        xlabel="Noise level (sigma)",
        ylabel="Relative MRT",
        title="All Parameters: Relative MRT vs Noise (by state)",
        legend=:outerright,
        size=(1000, 600),
        grid=true,
        xticks = (nsMod, string.(NOISE_LEVELS))
    )

    for state in all_states
        state_data = all_results_df[all_results_df.State .== state, :]
        
        # Group by noise level
        grouped = combine(groupby(state_data, :NoiseLevel)) do group
            (
                MeanRelMRT = mean(group.RelativeMRT),
                StdRelMRT = std(group.RelativeMRT)
            )
        end
        noise = grouped.NoiseLevel
        plot!(p7, lt(noise),
            grouped.MeanRelMRT,
            ribbon=grouped.StdRelMRT,
            marker=:circle,
            linewidth=2,
            label="State $state",
            fillalpha=0.2)
    end
    # plot!(p7, xticks=(log10.(1 .+ noise), noise))
    hline!([1.0], linestyle=:dash, color=:black, label="", alpha=0.5)
    savefig(p7, "figures/summary/all_params_relative_mrt.png")
    println("  ✓ Saved: all_params_relative_mrt.png")

    # Plot 7: Heatmap of relative MRT
    println("\nCreating heatmap...")

    # Pivot data for heatmap
    for param_type in lowercase.(category)
        type_data = all_results_df[all_results_df.ParamType .== param_type, :]
        
        if nrow(type_data) == 0
            continue
        end
        
        # Get unique combinations
        unique_params = unique(type_data.ParamID)
        unique_noises = sort(unique(type_data.NoiseLevel))
        
        # Find dominant state for this parameter type
        det_data = type_data[type_data.NoiseLevel .== 0.0, :]

        if nrow(det_data) == 0
            @warn "No deterministic data for $param_type"
            continue
        end

        # Sort by MRT and get top 4
        state_means = combine(groupby(det_data, :State)) do group
            (MeanMRT = mean(group.MRT),)  # ✓ Calculate mean from :MRT column
        end

        # Sort and get top states
        state_means_sorted = sort(state_means, :MeanMRT, rev=true)
        n_states_to_plot = min(4, nrow(state_means_sorted))
        top_states = state_means_sorted[1:n_states_to_plot, :State]

        println("  Top $n_states_to_plot states for $param_type: $top_states")

        # Create 2x2 grid of heatmaps
        p_heat = plot(layout=(2, 2), size=(1200, 1000))

        for (state_idx, state) in enumerate(top_states)
            # Create matrix for this state
            heatmap_data = zeros(length(unique_params), length(unique_noises))
            
            for (i, param_id) in enumerate(unique_params)
                for (j, noise) in enumerate(unique_noises)
                    subset = type_data[(type_data.ParamID .== param_id) .& 
                                    (type_data.NoiseLevel .== noise) .&
                                    (type_data.State .== state), :]
                    if nrow(subset) > 0
                        heatmap_data[i, j] = first(subset.RelativeMRT)
                    end
                end
            end
            
            # Plot in appropriate subplot
            heatmap!(p_heat[state_idx], 
                    heatmap_data,
                    xticks=(1:length(unique_noises), string.(unique_noises)),
                    yticks=(1:length(unique_params), string.(unique_params)),
                    xlabel=state_idx > 2 ? "Noise level (sigma)" : "",  # Only bottom row
                    ylabel=state_idx % 2 == 1 ? "Parameter ID" : "",  # Only left column
                    title="State $state",
                    colorbar_title="Rel. MRT",
                    color=:viridis,
                    clims=(0, maximum(heatmap_data)))  # Same color scale
        end

        # Overall title
        plot!(p_heat, plot_title="$param_type: Top $n_states_to_plot States - Relative MRT",
            titlefontsize=14)

        savefig(p_heat, "figures/summary/$(param_type)_heatmap_top4.png")
        println("  ✓ Saved: $(param_type)_heatmap_top4.png")
    end

    # ============================================================
    # SUMMARY STATISTICS TABLE
    # ============================================================

    println("\n" * "="^70)
    println("SUMMARY STATISTICS")
    println("="^70)

    summary_table = combine(groupby(all_results_df, [:ParamType, :NoiseLevel])) do group
        (
            NumParams = length(unique(group.ParamID)),
            MeanSwitches = mean(group.MeanSwitches),
            StdSwitches = std(group.MeanSwitches),
            MeanRelMRT = mean(group.RelativeMRT),
            StdRelMRT = std(group.RelativeMRT)
        )
    end

    println(summary_table)
    CSV.write("results/summary_statistics.csv", summary_table)

    # ============================================================
    # FINAL SUMMARY
    # ============================================================

    println("\n" * "="^70)
    println("✅ ANALYSIS COMPLETE")
    println("="^70)

    println("\nGenerated files:")
    println("\n📊 Data:")
    println("  • results/all_parameters_results.csv - Master dataset")
    println("  • results/aggregate_statistics.csv - Aggregated by type/noise")
    println("  • results/summary_statistics.csv - Summary table")
    println("  • results/param*_results.csv - Individual parameter results")

    println("\n📈 Individual plots:")
    println("  • figures/individual/param*_mrt.png")
    println("  • figures/individual/param*_switches.png")

    println("\n📊 Summary plots:")
    println("  • figures/summary/monostable_relative_mrt.png")
    println("  • figures/summary/bistable_relative_mrt.png")
    println("  • figures/summary/monostable_switches.png")
    println("  • figures/summary/bistable_switches.png")
    println("  • figures/summary/monostable_vs_bistable_mrt.png")
    println("  • figures/summary/monostable_vs_bistable_switches.png")
    println("  • figures/summary/all_params_relative_mrt.png")
    println("  • figures/summary/*_heatmap.png")

    println("\n" * "="^70)

    cd("..")
end
cd("..")
