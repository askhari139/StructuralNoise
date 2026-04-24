using JSON

sourceDir = get(ENV, "RACIPE_SOURCE", pwd())*"/"
include(joinpath(sourceDir*"scripts/parse_args.jl"))
include(joinpath(sourceDir*"scripts/parallel_run_utils.jl"))
include(joinpath(sourceDir*"scripts/config_utils.jl"))

# ============================================================
# PARSE ARGUMENTS
# ============================================================

args = parse_named_args(defaults=Dict(
    "work-dir" => "work",
    "noise-mode" => "Additive",
    "num-sims" => "25",
    "noise-levels" => "0.0,0.001,0.005,0.01,0.05,0.1",
    "run-mode" => "parallel",
    "num-threads" => "4",
    "log-dir" => "logs", 
    "network" => "TS", 
    "deterministic" => "false",
    "resample" => "true"
))


NOISE_MODE = get_arg(args, "noise-mode", "Additive")
NUM_SIMS = get_arg(args, "num-sims", 25, type=Int)
NOISE_LEVELS = get_arg(args, "noise-levels", [0.0, 0.001, 0.005, 0.01, 0.05, 0.1], type=Vector{Float64})
RUN_MODE = get_arg(args, "run-mode", "parallel")
NUM_THREADS = get_arg(args, "num-threads", 4, type=Int)
LOG_DIR = get_arg(args, "log-dir", "logs")
NETWORK = get_arg(args, "network", "TS")
WORK_DIR = get_arg(args, "work-dir", "work")
Deterministic = get_arg(args, "deterministic", false, type=Bool)
RESAMPLE = get_arg(args, "resample", true, type=Bool)
# WORK_DIR = joinpath(NOISE_MODE, NETWORK, WORK_DIR)
# ============================================================
# LOAD PARAMETERS
# ============================================================

param_file = joinpath(WORK_DIR, "selected_parameters.jld2")

if !isfile(param_file)
    error("Parameter file not found: $param_file\nRun: julia scripts/1_select_parameters.jl first")
end

println("="^70)
println("JOB SUBMISSION")
println("="^70)
println("Loading parameters from: $param_file")

param_data = load_parameter_config(param_file)

all_param_ids = param_data["param_ids"]
param_types = param_data["param_types"]
st_cats = unique(values(param_types))
st_cats_all = ["monostable", "bistable", "tristable", "tetrastable"]
stability_class = [x in st_cats_all for x in st_cats]
NETWORK = param_data["network"]
PARAM_TYPE = Symbol(param_data["param_type"])

println("  Network: $NETWORK")
println("  Parameters to analyze: $(length(all_param_ids))")
println("  Noise mode: $NOISE_MODE")
println("  Simulations per level: $NUM_SIMS")
println("="^70)

# ============================================================
# SAVE JOB CONFIGURATION
# ============================================================

job_config = Dict(
    "network" => NETWORK,
    "noise_mode" => NOISE_MODE,
    "param_type" => string(PARAM_TYPE),
    "num_sims" => NUM_SIMS,
    "noise_levels" => NOISE_LEVELS,
    "param_ids" => all_param_ids,
    "param_types" => param_types,
    "timestamp" => string(time())
)

mkpath(WORK_DIR)
save_job_config(joinpath(WORK_DIR, "job_config.jld2"), job_config)
# ============================================================
# SUBMIT JOBS
# ============================================================
script = "3_analyze_single_parameter.jl"
if Deterministic
    script = "3_analyze_single_parameter_det.jl"
end
if RUN_MODE == "serial"
    println("\n⚠️  Serial mode - running locally one by one")
    println("This will take approximately $(length(all_param_ids) * 40) seconds")
    println("\nConsider using: run-mode=parallel")
    
    # Run serially
    for param_id in all_param_ids
        cmd = ```
            julia --project=. 
            scripts/$script 
            param-id=$param_id
            work-dir=$WORK_DIR
            ```
        println("\nProcessing parameter $param_id...")
        run(cmd)
    end
    
elseif RUN_MODE == "parallel"
    println("\nSubmitting parallel jobs...")
    function has_slurm()
        try
            run(pipeline(`which sbatch`, stdout=devnull, stderr=devnull))
            return true
        catch
            return false
        end
    end
    # Detect cluster or use shell parallelism
    HAS_SLURM = has_slurm()
    
    # For parallel mode, we need stability class info
    # Extract from param_types
    # stability_class = [true, true, false, false]  # Default
    
    if HAS_SLURM
        println("Using SLURM scheduler")
        mkpath(LOG_DIR)
        submit_slurm_job_array(
            all_param_ids, NOISE_MODE, NETWORK, PARAM_TYPE, NUM_SIMS,
            NOISE_LEVELS, stability_class, LOG_DIR;
            deterministic = Deterministic, resample = RESAMPLE,
            dataFolder = joinpath(sourceDir, "data"),
            cpus=1, mem="8G", time="2:00:00"
        )
    else
        println("Using shell parallelization")
        NUM_THREADS = min(NUM_THREADS, Sys.CPU_THREADS)
        mkpath(LOG_DIR)
        run_parallel_shell(
            all_param_ids, NOISE_MODE, NETWORK, PARAM_TYPE, NUM_SIMS,
            NOISE_LEVELS, stability_class;
            log_dir=LOG_DIR, max_parallel=NUM_THREADS
        )
    end
    
else
    error("Unknown run-mode: $RUN_MODE. Use 'serial' or 'parallel'")
end

println("\n" * "="^70)
println("✓ JOB SUBMISSION COMPLETE")
println("="^70)

if RUN_MODE == "parallel"
    if HAS_SLURM
        println("Monitor with: squeue -u \$USER")
        println("Check logs: $LOG_DIR/param_*.out")
    else
        println("Check logs: $LOG_DIR/param_*.log")
    end
    println("\nAfter jobs complete, run: julia scripts/4_collect_results.jl")
else
    println("\nNext step: julia scripts/4_collect_results.jl")
end