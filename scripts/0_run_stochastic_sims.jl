"""
Master orchestration script for running analysis across multiple networks and noise modes

Usage:
    # Run full pipeline
    julia scripts/0_run_all.jl \\
        networks=TS,EMT \\
        noise-modes=Additive,Multiplicative \\
        run-mode=parallel

    # Just collect and plot results
    julia scripts/0_run_all.jl \\
        networks=TS,EMT \\
        noise-modes=Additive,Multiplicative \\
        collect-only=true

    # Check status
    julia scripts/0_run_all.jl \\
        networks=TS,EMT \\
        noise-modes=Additive,Multiplicative \\
        status=true
"""

using JSON
using Dates

sourceDir = get(ENV, "RACIPE_SOURCE", pwd())
include(sourceDir*"/scripts/parse_args.jl")
include(sourceDir*"/scripts/discord_notifier.jl")

# ============================================================
# PARSE ARGUMENTS
# ============================================================

args = parse_named_args(defaults=Dict(
    "networks" => "TS",
    "noise-modes" => "Additive",
    "param-type" => "FoldChange",
    "max-params" => "10",
    "stability-class" => "TTFF",
    "num-sims" => "25",
    "noise-levels" => "0.0,0.001,0.005,0.01,0.05,0.1",
    "saveat" => "10.0",
    "run-mode" => "parallel",
    "num-threads" => "4",
    "collect-only" => "false",
    "status" => "false"
))

NETWORKS = get_arg(args, "networks", ["TS"], type=Vector{String})
NOISE_MODES = get_arg(args, "noise-modes", ["Additive"], type=Vector{String})
PARAM_TYPE = get_arg(args, "param-type", "FoldChange")
MAX_PARAMS = get_arg(args, "max-params", 10, type=Int)
STABILITY_CLASS = get_arg(args, "stability-class", [true, true, false, false], type=Vector{Bool})
NUM_SIMS = get_arg(args, "num-sims", 25, type=Int)
NOISE_LEVELS = get_arg(args, "noise-levels", [0.0, 0.001, 0.005, 0.01, 0.05, 0.1], type=Vector{Float64})
SAVEAT = get_arg(args, "saveat", 10.0, type=Float64)
RUN_MODE = get_arg(args, "run-mode", "parallel")
NUM_THREADS = get_arg(args, "num-threads", 4, type=Int)
COLLECT_ONLY = get_arg(args, "collect-only", false, type=Bool)
STATUS_CHECK = get_arg(args, "status", false, type=Bool)

# ============================================================
# CREATE COMBINATIONS
# ============================================================

combinations = [(net, mode) for net in NETWORKS for mode in NOISE_MODES]

println("="^70)
println("MASTER ORCHESTRATION SCRIPT")
println("="^70)
println("Networks: $(join(NETWORKS, ", "))")
println("Noise modes: $(join(NOISE_MODES, ", "))")
println("Total combinations: $(length(combinations))")
println("="^70)

# ============================================================
# STATUS CHECK MODE
# ============================================================

if STATUS_CHECK
    println("\n" * "="^70)
    println("STATUS CHECK")
    println("="^70)
    
    status_table = []
    
    for (network, noise_mode) in combinations
        work_dir = joinpath(noise_mode, network)
        
        # Check what exists
        has_params = isfile(joinpath(work_dir, "selected_parameters.json"))
        has_config = isfile(joinpath(work_dir, "job_config.json"))
        
        # Count result files
        results_dir = joinpath(work_dir, "results")
        n_results = 0
        expected_params = 0
        
        if has_params
            param_data = JSON.parsefile(joinpath(work_dir, "selected_parameters.json"))
            expected_params = length(param_data["param_ids"])
            
            if isdir(results_dir)
                result_files = filter(f -> startswith(f, "param_") && endswith(f, ".csv"), 
                                    readdir(results_dir))
                n_results = length(result_files)
            end
        end
        
        has_combined = isfile(joinpath(work_dir, "results", "all_parameters_results.csv"))
        has_plots = isdir(joinpath(work_dir, "figures", "summary"))
        
        # Status
        if !has_params
            status = "❌ Not started"
        elseif n_results == 0
            status = "⏳ Parameters selected (0/$expected_params analyzed)"
        elseif n_results < expected_params
            status = "⏳ In progress ($n_results/$expected_params)"
        elseif !has_combined
            status = "⚠️  Ready to collect ($n_results/$expected_params)"
        elseif !has_plots
            status = "⚠️  Ready to plot"
        else
            status = "✅ Complete"
        end
        
        push!(status_table, (
            Network = network,
            NoiseMode = noise_mode,
            Status = status,
            Results = "$n_results/$expected_params"
        ))
    end
    
    # Print status table
    println("\n" * rpad("Network", 12) * rpad("Noise Mode", 18) * rpad("Status", 40) * "Results")
    println("-"^70)
    for row in status_table
        println(rpad(row.Network, 12) * rpad(row.NoiseMode, 18) * rpad(row.Status, 40) * row.Results)
    end
    
    println("\n" * "="^70)
    exit(0)
end

# ============================================================
# COLLECT-ONLY MODE
# ============================================================

if COLLECT_ONLY
    println("\n" * "="^70)
    println("COLLECT AND PLOT MODE")
    println("="^70)
    
    local successful_collections = 0
    
    for (network, noise_mode) in combinations
        println("\n--- $noise_mode / $network ---")
        
        work_dir = joinpath(noise_mode, network)
        
        if !isdir(work_dir)
            @warn "Directory not found: $work_dir (skipping)"
            continue
        end
        
        # Run collection
        println("  Collecting results...")
        collect_cmd = `julia --project=. scripts/4_collect_results.jl work-dir=$work_dir`
        
        try
            run(collect_cmd)
            println("  ✓ Results collected")
        catch e
            @warn "  ✗ Collection failed: $e"
            continue
        end
        
        # Run plotting
        println("  Creating plots...")
        plot_cmd = `julia --project=. scripts/5_create_plots.jl work-dir=$work_dir`
        
        try
            run(plot_cmd)
            println("  ✓ Plots created")
            successful_collections += 1
        catch e
            @warn "  ✗ Plotting failed: $e"
        end
    end
    
    println("\n" * "="^70)
    println("✓ COLLECTION COMPLETE")
    println("="^70)
    
    # Notify completion
    notify_collection_complete(successful_collections)
    
    exit(0)
end

# ============================================================
# MAIN PIPELINE
# ============================================================

println("\n" * "="^70)
println("RUNNING FULL PIPELINE")
println("="^70)

# Send start notification
notify_pipeline_start(NETWORKS, NOISE_MODES)

# Track all combinations
tracking = Dict{Tuple{String,String}, Dict}()
all_param_counts = Dict{Tuple{String,String}, Int}()

for (network, noise_mode) in combinations
    println("\n" * "="^70)
    println("COMBINATION: $noise_mode / $network")
    println("="^70)
    
    work_dir = joinpath(noise_mode, network)
    log_dir = joinpath(work_dir, "logs")
    
    tracking[(network, noise_mode)] = Dict(
        "work_dir" => work_dir,
        "started" => string(now()),
        "status" => "running"
    )
    
    # ============================================================
    # STEP 1: SELECT PARAMETERS
    # ============================================================
    
    println("\n[1/2] Selecting parameters...")
    
    step1_cmd = ```
        julia --project=. 
        scripts/1_select_parameters.jl 
        network=$network
        noise-mode=$noise_mode
        param-type=$PARAM_TYPE
        max-params=$(string(MAX_PARAMS))
        stability-class=$(join([x ? "T" : "F" for x in STABILITY_CLASS], ""))
        output-dir=$work_dir
    ```
    
    try
        run(step1_cmd)
        println("✓ Parameters selected")
        
        # Load to get parameter count
        param_config = JSON.parsefile(joinpath(work_dir, "selected_parameters.json"))
        all_param_counts[(network, noise_mode)] = length(param_config["param_ids"])
        
    catch e
        @error "Parameter selection failed for $noise_mode/$network: $e"
        tracking[(network, noise_mode)]["status"] = "failed_step1"
        tracking[(network, noise_mode)]["error"] = string(e)
        continue
    end
    
    # ============================================================
    # STEP 2: SUBMIT JOBS
    # ============================================================
    
    println("\n[2/2] Submitting jobs...")
    
    step2_cmd = ```
        julia --project=. 
        scripts/2_submit_jobs.jl 
        work-dir=$work_dir
        noise-mode=$noise_mode
        num-sims=$(string(NUM_SIMS))
        noise-levels=$(join(NOISE_LEVELS, ","))
        run-mode=$RUN_MODE
        num-threads=$(string(NUM_THREADS))
        log-dir=$log_dir
        saveat=$(string(SAVEAT))
    ```
    
    try
        run(step2_cmd)
        println("✓ Jobs submitted")
        tracking[(network, noise_mode)]["status"] = "jobs_submitted"
    catch e
        @error "Job submission failed for $noise_mode/$network: $e"
        tracking[(network, noise_mode)]["status"] = "failed_step2"
        tracking[(network, noise_mode)]["error"] = string(e)
        continue
    end
end

# ============================================================
# START PROGRESS MONITORING
# ============================================================

if RUN_MODE != "serial"
    println("\n" * "="^70)
    println("STARTING PROGRESS MONITOR")
    println("="^70)
    
    # Calculate total parameters across all combinations
    total_params = sum(values(all_param_counts))
    
    # Monitor all work directories
    monitor_dirs = [tracking[combo]["work_dir"] for combo in keys(tracking)]
    
    # Start background monitoring task
    monitor_task = @async begin
        start_time = time()
        
        while true
            sleep(600)  # 10 minutes
            
            # Count total completed across all combinations
            total_completed = 0
            for work_dir in monitor_dirs
                results_dir = joinpath(work_dir, "results")
                if isdir(results_dir)
                    result_files = filter(f -> startswith(f, "param_") && endswith(f, ".csv"),
                                        readdir(results_dir))
                    total_completed += length(result_files)
                end
            end
            
            elapsed_min = (time() - start_time) / 60
            notify_progress(total_completed, total_params, elapsed_min)
            
            # Stop if all complete
            if total_completed >= total_params
                break
            end
        end
    end
    
    println("✓ Progress monitor started (updates every 10 minutes)")
end

# ============================================================
# SAVE TRACKING INFO
# ============================================================

tracking_file = "pipeline_tracking.json"

tracking_save = Dict(
    string(k) => v for (k, v) in tracking
)

open(tracking_file, "w") do f
    JSON.print(f, tracking_save, 4)
end

println("\n" * "="^70)
println("✓ PIPELINE SETUP COMPLETE")
println("="^70)

println("\nSubmitted $(length(combinations)) combination(s):")
for (network, noise_mode) in combinations
    status = tracking[(network, noise_mode)]["status"]
    println("  $noise_mode/$network: $status")
end

println("\nTracking saved to: $tracking_file")

if RUN_MODE == "serial"
    println("\nAll simulations complete! Next steps:")
    println("  1. julia scripts/0_run_all.jl $(join(ARGS, " ")) collect-only=true")
    
    # Notify simulations complete
    total_time = sum(get(tracking[combo], "elapsed", 0.0) for combo in keys(tracking))
    notify_simulations_complete(length(combinations), total_time)
else
    println("\nJobs are running. Monitor progress with:")
    println("  julia scripts/0_run_all.jl $(join(ARGS, " ")) status=true")
    println("\nWhen complete, collect results with:")
    println("  julia scripts/0_run_all.jl $(join(ARGS, " ")) collect-only=true")
end

println("\n" * "="^70)


"julia scripts/0_run_all.jl networks=TS num-threads=120 noise-modes=Additive,Jumping,Extreme max-params=100 stability-class=TTTF run-mode=parallel deterministic=true poll-interval=300"

"julia scripts/0_run_all.jl networks=TS num-threads=120 noise-modes=Additive,Jumping,Extreme max-params=100 stability-class=TTTF run-mode=parallel deterministic=false resample=true poll-interval=300"

"julia scripts/0_run_existing.jl networks=TS num-threads=120 noise-modes=Additive,Jumping,Extreme max-params=100 stability-class=TTTF run-mode=parallel deterministic=false poll-interval=300"

"julia scripts/0_run_all.jl networks=TS num-threads=120 noise-modes=Jumping max-params=100 stability-class=TTTF run-mode=parallel poll-interval=100"