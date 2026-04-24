using JSON
using DataFrames
using CSV
using Statistics
using JLD2
sourceDir = get(ENV, "RACIPE_SOURCE", pwd()) * "/"
dataFolder = joinpath(sourceDir, "data")
y1 = @elapsed include(joinpath(sourceDir * "/scripts/stochastic_setup.jl"))
println("Loading libraries took $(round(y1, digits=2)) seconds.")
include(joinpath(sourceDir * "scripts/parse_args.jl"))
include(joinpath(sourceDir * "scripts/config_utils.jl"))

# ============================================================
# PARSE ARGUMENTS
# ============================================================

args = parse_named_args(defaults=Dict(
    "param-id"   => "0",
    "work-dir"   => ".",
    "network"    => "TS",
    "noise-mode" => "Additive"
))

PARAM_ID   = get_arg(args, "param-id",   0,         type=Int)
NOISE_MODE = get_arg(args, "noise-mode", "Additive")
NETWORK    = get_arg(args, "network",    "TS")

# FIX #11: actually use the work-dir argument instead of hard-coding it
WORK_DIR = get_arg(args, "work-dir", joinpath(NOISE_MODE, NETWORK))
if WORK_DIR == "."
    WORK_DIR = joinpath(NOISE_MODE, NETWORK)
end
println(WORK_DIR)

PARAM_ID == 0 && error("Must specify param-id=XXX")

println("=" ^ 70)
println("ANALYZING PARAMETER $PARAM_ID")
println("=" ^ 70)

# ============================================================
# LOAD CONFIGURATION
# ============================================================

param_file = joinpath(WORK_DIR, "selected_parameters.jld2")
job_file   = joinpath(WORK_DIR, "job_config.jld2")

(isfile(param_file) && isfile(job_file)) ||
    error("Configuration files not found in $WORK_DIR\nRun steps 1 and 2 first")

param_data = load_parameter_config(param_file)
job_config = load_job_config(job_file)

NETWORK           = param_data["network"]
NODE_NAMES        = param_data["node_names"]
lambda_indices         = param_data["lambda_indices"]
max_lambdas            = param_data["max_lambdas"]
min_lambdas            = param_data["min_lambdas"]
racipe_thresholds = param_data["racipe_thresholds"]

NOISE_MODE   = job_config["noise_mode"]
NUM_SIMS     = job_config["num_sims"]
NOISE_LEVELS = job_config["noise_levels"]
PARAM_TYPE   = Symbol(job_config["param_type"])

param_types = param_data["param_types"]

# FIX #10: JSON deserialises integer keys as strings — always look up as string
# param_type_key = string(PARAM_ID)
param_type_key = haskey(param_types, string(PARAM_ID)) ? string(PARAM_ID) : PARAM_ID
# param_type = param_types[param_type_key]
haskey(param_types, param_type_key) ||
    error("Parameter $PARAM_ID not found in param_types. Available: $(keys(param_types))")
param_type = param_types[param_type_key]

println("  Network       : $NETWORK")
println("  Parameter type: $param_type")
println("  Noise mode    : $NOISE_MODE")
println("=" ^ 70)

# ============================================================
# LOAD DATA
# ============================================================

cd("data")

PRS_FILE        = NETWORK * ".prs"
PARAMETERS_FILE = NETWORK * "_parameters.dat"
SOLUTIONS_FILE  = NETWORK * "_solution.dat"
ODE_FILE        = sourceDir * "src/" * NETWORK * "_ode.jl"

prs             = read_prs(PRS_FILE)
params_data     = read_parameters(PARAMETERS_FILE, prs)
solutions_data  = read_solutions(SOLUTIONS_FILE, prs)

include(ODE_FILE)

cd("..")

# ============================================================
# GET PARAMETER DATA
# ============================================================

param_row = params_data.data[params_data.data.ParamID .== PARAM_ID, :]
nrow(param_row) > 0 || error("Parameter $PARAM_ID not found in data")

param_vector = [param_row[1, Symbol(name)] for name in prs.names]
upper_limits = [param_row[1, Symbol("Prod_of_"*node)]/param_row[1, Symbol("Deg_of_"*node)] for node in NODE_NAMES]
A = rand(100, length(NODE_NAMES))
u0List = [A[i, :].*upper_limits for i in 1:size(A, 1)]

jld = joinpath(dataFolder, "lambda_dists_"*NOISE_MODE*".jld2")
if (isfile(jld))
    @load jld lambda_inh lambda_act
else
    error("Lambda distribution not found.")
end


function replace_lambdas(param_vector, lambda_indices, max_lambdas, noise,
                         lambda_inh, lambda_act)
    p = copy(param_vector)          # never mutate the base vector
    for l in eachindex(lambda_indices)
        idx = lambda_indices[l]
        lambda = p[idx]
        if max_lambdas[l] <= 1.0 
            lambda = round(lambda*100, digits = 0)/100
        else
            lambda = round(lambda)
        end
        if max_lambdas[l] <= 1.0         # inhibitory: lambda ∈ (0, 1)
            p[idx] = rand(lambda_inh[noise][lambda])
        else                         # activating: lambda ∈ (1, ∞)
            p[idx] = rand(lambda_act[noise][lambda])
        end
    end
    return p
end

function replace_lambdas_uniform(param_vector, lambda_indices, max_lambdas)
    p = copy(param_vector)
    r = rand(length(lambda_indices))        # never mutate the base vector
    for l in eachindex(lambda_indices)
        idx = lambda_indices[l]
        lambda = p[idx]
        rnd = r[l]
        if max_lambdas[l] <= 1.0 
            lambda = rnd * (0.99) + 0.01
        else
            lambda = rnd * 99.1 + 1.0
        end
        p[idx] = lambda
    end
    return p
end

# ============================================================
# RUN ANALYSIS
# ============================================================

println("\nRunning stochastic simulations...")
start_time = time()

TSPAN = (0.0, 1000.0)

try
    results_all = DataFrame[]
    transitions_all = DataFrame[]
    for iter in 1:10
        Random.seed!(rand(1:10000))  # different seed per iteration for lambda sampling
        all_results = Dict{Float64, Vector{StochasticResult}}()
        replaced_lambdas = Dict{Float64, Vector{Float64}}()
        y1 = 0.0
        for noise in NOISE_LEVELS
            # global y1
            p_noise = replace_lambdas(param_vector, lambda_indices, max_lambdas, noise, lambda_inh, lambda_act)
            if noise == 0.0
                p_noise = copy(param_vector)
            end
            if noise == maximum(NOISE_LEVELS)
                println(p_noise[lambda_indices])
            end
            replaced_lambdas[noise] = p_noise[lambda_indices]
            y = 0.0
            results = run_multiple_stochastic_simulations(
                ode_system!, p_noise, prs.names, lambda_indices, NODE_NAMES,
                num_sims=100, tspan=TSPAN, sigma=0.0,
                u0List = u0List, racipe_thresholds = racipe_thresholds,
                max_lambdas=max_lambdas, min_lambdas=min_lambdas, noise_mode = NOISE_MODE,
                saveat=1.0
            )
            # y = @elapsed results = analyze_noise_effects_det(
            #     ode_system!,
            #     p_noise,
            #     prs.names,
            #     lambda_indices,
            #     NODE_NAMES;
            #     # sigma_values         = NOISE_LEVELS,
            #     num_sims         = 100,
            #     tspan            = TSPAN,
            #     u0List           = u0List,
            #     racipe_thresholds= racipe_thresholds,
            #     max_lambdas           = max_lambdas,
            #     min_lambdas           = min_lambdas,
            #     noise_mode       = NOISE_MODE,
            #     saveat           = 1.0
            # )
            all_results[noise] = results
            y1 = y1 +y
        end
        summary = create_summary_dataframe(all_results, NODE_NAMES)

        println("Simulations took $(round(y1, digits=2)) seconds")

        y1 = @elapsed deterministic_mrt = aggregate_mrt(all_results[0.0])
        println("aggregate_mrt took $(round(y1, digits=2)) seconds")

        # ---- Results DataFrame ----
        results_df = DataFrame(
            ParamID      = Int[],
            ParamType    = String[],
            NoiseLevel   = Float64[],
            State        = String[],
            MRT          = Float64[],
            RelativeMRT  = Float64[],
            MeanSwitches = Float64[],
            StdSwitches  = Float64[]
        )
        for (l, idx) in enumerate(lambda_indices)
            results_df[!, Symbol("lambda_$(prs.names[idx])")] .= Float64[]
        end

        transitions_df = DataFrame(
            ParamID    = Int[],
            ParamType  = String[],
            NoiseLevel = Float64[],
            Transition = String[],
            Count      = Float64[]
        )

        for sigma in NOISE_LEVELS
            results   = all_results[sigma]
            mean_mrt  = aggregate_mrt(results)
            mean_counts = aggregate_transitions(results)
            switches  = [r.switches for r in results]

            for (state, mrt) in mean_mrt
                det_mrt = get(deterministic_mrt, state, 0.0)
                rel_mrt = 2.0^(mrt - det_mrt)
                
                row = Dict(
                    :ParamID      => PARAM_ID,
                    :ParamType    => param_type,
                    :NoiseLevel   => sigma,
                    :State        => string(state),
                    :MRT          => mrt,
                    :RelativeMRT  => rel_mrt,
                    :MeanSwitches => mean(switches),
                    :StdSwitches  => std(switches)
                )
                for (l, idx) in enumerate(lambda_indices)
                    row[Symbol("lambda_$(prs.names[idx])")] = replaced_lambdas[sigma][l]
                end
                push!(results_df, row)
            end

            for (trans, count) in mean_counts
                push!(transitions_df, (
                    ParamID    = PARAM_ID,
                    ParamType  = param_type,
                    NoiseLevel = sigma,
                    Transition = string(trans),
                    Count      = count
                ))
            end
        end
        results_df[!, Symbol("Iteration")] .= iter 
        push!(results_all, results_df)
        transitions_df[!, Symbol("Iteration")] .= iter
        push!(transitions_all, transitions_df)
    end

    output_dir  = joinpath(WORK_DIR, "results")
    mkpath(output_dir)
    output_file = joinpath(output_dir, "param_$(PARAM_ID).csv")
    CSV.write(output_file, vcat(results_all...))
    CSV.write(replace(output_file, ".csv" => "_transitions.csv"), vcat(transitions_all...))

    elapsed = time() - start_time
    println("\n" * "=" ^ 70)
    println("✓ ANALYSIS COMPLETE")
    println("=" ^ 70)
    println("Time   : $(round(elapsed, digits=1)) seconds")
    println("Results: $output_file")

catch e
    println("\n" * "=" ^ 70)
    println("✗ ANALYSIS FAILED")
    println("=" ^ 70)
    println("Error: $e")
    println(stacktrace(catch_backtrace()))
    exit(1)
end