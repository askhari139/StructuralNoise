using JSON
using DataFrames
using CSV
using Statistics

sourceDir = get(ENV, "RACIPE_SOURCE", pwd()) * "/"
y1 = @elapsed include(sourceDir * "/scripts/stochastic_setup.jl")
println("Loading libraries took $(round(y1, digits=2)) seconds.")
include(sourceDir * "scripts/parse_args.jl")
include(sourceDir * "scripts/config_utils.jl")

args = parse_named_args(defaults=Dict(
    "param-id"   => "0",
    "work-dir"   => ".",
    "network"    => "TS",
    "noise-mode" => "Additive"
))

PARAM_ID   = get_arg(args, "param-id",   0,         type=Int)
NOISE_MODE = get_arg(args, "noise-mode", "Additive")
NETWORK    = get_arg(args, "network",    "TS")
WORK_DIR = get_arg(args, "work-dir", joinpath(NOISE_MODE, NETWORK))
# WORK_DIR = joinpath(WORK_DIR, NOISE_MODE, NETWORK)
println(WORK_DIR)
# mkpath(WORK_DIR)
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

param_row = params_data.data[params_data.data.ParamID .== PARAM_ID, :]
nrow(param_row) > 0 || error("Parameter $PARAM_ID not found in data")

param_vector = [param_row[1, Symbol(name)] for name in prs.names]

u0List_stoch = Vector{Vector{Float64}}()
for row in eachrow(solutions_data.data[solutions_data.data.ParamID .== PARAM_ID, :])
    push!(u0List_stoch, [2.0^row[Symbol(node)] for node in NODE_NAMES])
end

upper_limits = [param_row[1, Symbol("Prod_of_"*node)]/param_row[1, Symbol("Deg_of_"*node)] for node in NODE_NAMES]
A = rand(100, length(NODE_NAMES))
u0List_det = [A[i, :].*upper_limits for i in 1:size(A, 1)]

solutions_det = Dict{Float64, DataFrame}()
solutions_stoch = Dict{Float64, DataFrame}()

for noise in NOISE_LEVELS
    # global y1
    y = @elapsed results, solutions = run_multiple_stochastic_simulations(
            ode_func!, param_vector, prs.names, lambda_indices, NODE_NAMES,
            num_sims=num_sims, tspan=tspan, sigma=noise,
            u0List = u0List, racipe_thresholds = racipe_thresholds,
            max_lambdas=max_lambdas, min_lambdas=min_lambdas, noise_mode = NOISE_MODE,
            saveat=1.0, getSolutions=true
        )
    solutions_stoch[noise] = solutions
    p_noise = replace_lambdas(param_vector, lambda_indices, max_lambdas, noise, lambda_inh, lambda_act)
    if noise == 0.0
        p_noise = copy(param_vector)
    end
    replaced_lambdas[noise] = p_noise[lambda_indices]
    y = @elapsed results, solutions = run_multiple_stochastic_simulations(
            ode_func!, p_noise, prs.names, lambda_indices, NODE_NAMES,
            num_sims=num_sims, tspan=tspan, sigma=0.0,
            u0List = u0List, racipe_thresholds = racipe_thresholds,
            max_lambdas=max_lambdas, min_lambdas=min_lambdas, noise_mode = NOISE_MODE,
            saveat=1.0
        )
    solutions_stochastic[noise] = solutions
end