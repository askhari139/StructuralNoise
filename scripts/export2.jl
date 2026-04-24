"""
export2.jl

For a fixed noise level, rank parameter sets by the spread in MRT across their
stored iterations (highest spread = largest phenotypic effect of lambda variation),
select the top-N, and for each:
  - Run 50 ICs through a shared deterministic burnin (T_BURNIN)
  - For each Iteration in the CSV, simulate the stochastic phase with the EXACT
    lambda values stored in that row (no resampling)
  - Plot burnin + stochastic phases on one continuous time axis
  - One column per Iteration, two rows per column (expression + discrete state)

Usage:
    julia --project=. scripts/export2.jl \\
        results-file=Deterministic/Additive/TS/results_det/all_parameters_results.csv \\
        network=TS \\
        work-dir=Deterministic/Additive/TS \\
        out-dir=figures/burnin_trajectories \\
        sigma=0.005 \\
        top-n=5 \\
        t-burnin=200.0 \\
        t-stoch=800.0 \\
        n-ics=50 \\
        saveat=1.0
"""

using Pkg

sourceDir = "/Users/kishorehari/Desktop/PostDoc/Abhay_Lakshmi/RACIPEdata"

Pkg.activate(sourceDir)

using DifferentialEquations
using DataFrames
using CSV
using Plots
using Statistics
using Random
using Base.Threads
using JLD2

# sourceDir = get(ENV, "RACIPE_SOURCE", pwd()) * "/"

include(joinpath(sourceDir, "scripts/stochastic_setup.jl"))
include(joinpath(sourceDir, "scripts/parse_args.jl"))
include(joinpath(sourceDir, "scripts/config_utils.jl"))
# dataFolder = joinpath(sourceDir, "data")
cd("Uniform")
dataFolder = joinpath(".", "data")
# ============================================================
# ARGUMENTS
# ============================================================

args = parse_named_args(defaults=Dict(
    "results-file" => "",
    "network"      => "TS",
    "work-dir"     => ".",
    "out-dir"      => "figures/burnin_trajectories",
    "sigma"        => "0.005",
    "top-n"        => "5",
    "t-burnin"     => "200.0",
    "t-stoch"      => "800.0",
    "n-ics"        => "50",
    "saveat"       => "1.0",
    "seed"         => "42",
    "noise-type"   => "additive",
    "niters"       => "10",
))

RESULTS_FILE = get_arg(args, "results-file", "")
NETWORK      = get_arg(args, "network",      "TS")
WORK_DIR     = get_arg(args, "work-dir",     ".")
OUT_DIR      = get_arg(args, "out-dir",      "figures/burnin_trajectories")
SIGMA        = get_arg(args, "sigma",        0.005,  type=Float64)
TOP_N        = get_arg(args, "top-n",        5,      type=Int)
T_BURNIN     = get_arg(args, "t-burnin",     500.0,  type=Float64)
T_STOCH      = get_arg(args, "t-stoch",      500.0,  type=Float64)
N_ICS        = get_arg(args, "n-ics",        50,     type=Int)
SAVEAT       = get_arg(args, "saveat",       50.0,    type=Float64)
SEED         = get_arg(args, "seed",         42,     type=Int)
NOISE_TYPE   = get_arg(args, "noise-type",   "Additive")
N_ITERS      = get_arg(args, "niters",       10,     type=Int)
# isempty(RESULTS_FILE) && error("Must supply results-file=<path>")
# isfile(RESULTS_FILE)  || error("Results file not found: $RESULTS_FILE")

mkpath(OUT_DIR)
# Random.seed!(SEED)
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
function get_lambda_dist(noise_mode::String, noise_level::Float64, min_lambda::Float64, max_lambda::Float64, lambda_init::Float64)
    lambda = lambda_init
    key = copy(lambda_init)
    lt = zeros(10000)
    trajectories = Float64[]
    for _ in 1:100
        noise = noise_level*randn(10000)
        lt[1] = key
        for t in 2:10000
            if noise_mode == "Additive"
                ln = lt[t-1] + noise[t]
            elseif noise_mode == "Multiplicative"
                ln = lt[t-1]*(1 + noise[t])
            elseif noise_mode == "Fluctuating"
                ln = lambda + noise[t]
            elseif noise_mode == "Jumping"
                ln = lt[t-1] + noise[t] > 0 ? noise_level : -1*noise_level
            elseif noise_mode == "Extreme"
                ln = lt[t-1] + noise[t] > 0 ? 1 : -1
            end
            lt[t] = max(min(ln, max_lambda), min_lambda)
        end
        trajectories = vcat(trajectories, lt[5000:end])
    end
    return trajectories
end

# ============================================================
# LOAD MODEL CONTEXT
# ============================================================

# param_file = joinpath(WORK_DIR, "selected_parameters.json")
# job_file   = joinpath(WORK_DIR, "job_config.json")
# (isfile(param_file) && isfile(job_file)) ||
#     error("Config files not found in $WORK_DIR")

# param_data        = load_parameter_config(param_file)


cd("data")
prs            = RACIPEdata.read_prs(NETWORK * ".prs")
params_data    = RACIPEdata.read_parameters(NETWORK * "_parameters.dat", prs)
lambda_indices = findall(contains.(prs.names, "Inh_of_") .| contains.(prs.names, "Act_of_"))
solutions_data = RACIPEdata.read_solutions(NETWORK * "_solution.dat", prs)
NODE_NAMES        = solutions_data.node_names
racipe_thresholds = 2.0 .^ [mean(solutions_data.data[:, Symbol(nd)]) for nd in NODE_NAMES]
include(joinpath(sourceDir, "src", NETWORK * "_ode.jl"))
cd("..")

# Lambda column names stored in the CSV
# lambda_names    = prs.names[lambda_indices]
# lambda_csv_cols = "lambda_" .* lambda_names
# println("Found lambda columns in CSV: $(lambda_csv_cols)")

# ============================================================
# STATE INDEX HELPERS
# ============================================================
n_nodes = length(NODE_NAMES)
all_states_enum = [Tuple(digits(i, base=2, pad=n_nodes) |> reverse)
                   for i in 0:(2^n_nodes - 1)]
state_labels    = ["(" * join(s, ",") * ")" for s in all_states_enum]
n_states        = length(all_states_enum)
state_index_map = Dict(all_states_enum[i] => i - 1 for i in 1:n_states)

@inline function discrete_index(u, thr)
    return get(state_index_map,
               Tuple(u[j] > thr[j] ? 1 : 0 for j in eachindex(thr)), 0)
end

# ============================================================
# LOAD CSV AND SELECT TOP-N PARAMS BY MRT SPREAD AT SIGMA
# ============================================================

# df = CSV.read(RESULTS_FILE, DataFrame)

# # for col in lambda_csv_cols
# #     col in names(df) ||
# #         error("Lambda column '$col' missing from CSV. Available: $(names(df))")
# # end

# # Filter to the requested noise level
# df_sigma = filter(row -> isapprox(row.NoiseLevel, SIGMA; atol=1e-9), df)
# isempty(df_sigma) && error("No rows found for sigma=$SIGMA in $RESULTS_FILE")

# # For each (ParamID, State) compute the range of MRT across Iterations.
# # A large range means the MRT of that state is strongly dependent on which
# # lambda was drawn — these are the most interesting cases to visualise.
# spread = combine(
#     groupby(df_sigma, [:ParamID, :State]),
#     :MRT => (x -> maximum(x) - minimum(x)) => :MRT_spread
# )

# # Score each ParamID by its maximum per-state spread
# param_scores = combine(
#     groupby(spread, :ParamID),
#     :MRT_spread => maximum => :max_spread
# )
# sort!(param_scores, :max_spread, rev=true)

top_params = readlines(joinpath(WORK_DIR, "paramOrder.txt"))
top_params = parse.(Int, top_params)
top_params = vcat(top_params[1:TOP_N], rand(top_params[TOP_N+1:end], TOP_N))
println("Top $TOP_N parameters by MRT spread at sigma=$SIGMA:")
# for (rank, pid) in enumerate(top_params)
#     sc = param_scores[param_scores.ParamID .== pid, :max_spread][1]
#     println("  $rank. ParamID $pid  (max MRT spread = $(round(sc, digits=4)))")
# end

# ============================================================
# SIMULATION HELPERS
# ============================================================

"""Burnin: returns (n_nodes × n_t) Float32 matrix, time vector, and endpoint."""
function run_burnin(u0, base_p)
    prob = ODEProblem(ode_system!, u0, (0.0, T_BURNIN), copy(base_p))
    sol  = solve(prob, Tsit5(); saveat=SAVEAT, reltol=1e-6, abstol=1e-7,
                 save_everystep=false)
    return Float32.(Array(sol)), Float32.(sol.t), copy(sol.u[end])
end

"""Stochastic phase with EXACT lambda values from CSV row."""
function run_stoch_phase(u0_end, base_p, NUM_SIMS)
    p = copy(base_p)
    sol = simulate_with_noise(ode_func!, u0_end, (T_BURNIN, T_BURNIN + T_STOCH), p, lambda_indices, sigma=SIGMA, saveat=SAVEAT, max_lambdas=[1.0, 1.0], min_lambdas=[0.01, 0.01],noise_mode = NOISE_TYPE)
    expr_mat       = Array(sol)
    discrete_states = discretize_trajectory(sol, racipe_thresholds)
    disc_index     = [get(state_index_map, s, 0) for s in discrete_states]

    return expr_mat, Float32.(sol.t), disc_index
end

function trajectories(param_id::Int, params_data, lambda_indices::Vector{Int},
                      racipe_thresholds::Vector{Float64}, state_index_map::Dict{Tuple{Int64, Int64}, Int64}, 
                      N_ITERS::Int, replace_lambda::Bool, SIGMA::Float64)
    println("\n=== ParamID=$param_id ===")

    # Base RACIPE parameter vector
    p_row = params_data.data[params_data.data.ParamID .== param_id, :]
    nrow(p_row) > 0 || (println("  ⚠ not in parameters file — skip"); return nothing)
    base_p = Float64[p_row[1, Symbol(nm)] for nm in prs.names]
    upper  = [p_row[1, Symbol("Prod_of_" * nd)] / p_row[1, Symbol("Deg_of_" * nd)]
              for nd in NODE_NAMES]

    # Initial conditions: RACIPE endpoints cycled to N_ICS
    
    u0_lims   = [p_row[1, Symbol("Prod_of_" * nd)] / p_row[1, Symbol("Deg_of_" * nd)]
                 for nd in NODE_NAMES]
    println(u0_lims)
    u0_list   = [rand(length(NODE_NAMES)) .* u0_lims for _ in 1:N_ICS]
    println(u0_list[1])

    # ------------------------------------------------------------------
    # BURNIN: run once per IC, reused across all iterations
    # ------------------------------------------------------------------
    for iter in 1:N_ITERS
        Random.seed!(rand(1:10000))  # different seed per iteration for lambda sampling
        
        p = copy(base_p)
        if replace_lambda
            for idx in eachindex(lambda_indices)
                lambda_inh = get_lambda_dist(NOISE_TYPE, SIGMA, 0.01, 1.0, base_p[lambda_indices][idx])
                p[lambda_indices[idx]] = rand(lambda_inh)
            end
        end
        println("  Burnin ($N_ICS ICs × T=$T_BURNIN)…")
        b_mats = Vector{Matrix{Float32}}(undef, N_ICS)
        b_t    = Vector{Float32}(undef, 0)   # same for all ICs; filled on first
        b_ends = Vector{Vector{Float64}}(undef, N_ICS)
        for i in 1:N_ICS
            mat, t, ep = run_burnin(u0_list[i], p)
            b_mats[i]  = mat
            i == 1 && (b_t = t)
            b_ends[i]  = ep
        end

        fig = plot(layout=(2, 1), size=(800, 680))   # 2 rows, 1 column per figure
        
        for i in 1:N_ICS
            # println("  Iteration $iter: simulating stochastic phase for IC $i with lambda values $(join([round(p[idx], digits=3) for idx in lambda_indices], ", "))")
            sol = simulate_with_noise(ode_system!, b_ends[i], (T_BURNIN, T_BURNIN + T_STOCH),
                base_p, lambda_indices; sigma=SIGMA, saveat=SAVEAT,
                max_lambdas=[1.0,1.0], min_lambdas=[0.01,0.01], noise_mode=NOISE_TYPE)

            expr_mat       = Array(sol)
            discrete_states = discretize_trajectory(sol, racipe_thresholds)
            disc_index     = [get(state_index_map, s, 0) for s in discrete_states]

            # Expression panel (row 1)
            for nd in 1:n_nodes
                plot!(fig[1], vcat(b_t, sol.t), vcat(b_mats[i][nd,:], expr_mat[nd,:]);
                    color=NODE_COLORS[nd], alpha=0.35, linewidth=0.8, label="")
            end

            # Discrete state panel (row 2)
            b_disc = [get(state_index_map,
                        Tuple(b_mats[i][:, k] .> racipe_thresholds), 0)
                    for k in axes(b_mats[i], 2)]
            plot!(fig[2], vcat(b_t, sol.t), vcat(b_disc, disc_index);
                color=:steelblue, alpha=0.35, linewidth=0.8, label="")
        end

        vline!(fig[1], [T_BURNIN]; color=:black, linestyle=:dot, linewidth=1.5, label="")
        vline!(fig[2], [T_BURNIN]; color=:black, linestyle=:dot, linewidth=1.5, label="")
        for nd in 1:n_nodes
            hline!(fig[1], [racipe_thresholds[nd]];
                color=NODE_COLORS[nd], linestyle=:dash, linewidth=1.2, label="")
        end
        plot!(fig[2]; yticks=(0:(n_states-1), state_labels),
            ylims=(-0.5, n_states-0.5), xlabel="Time")

        # lambda_str = join(["$(lambda_names[k])=$(round(lambda_vals[k], digits=4))"
        #             for k in eachindex(lambda_names)], "  ")
        plot!(fig; plot_title="ParamID $param_id | Iter $iter | sigma=$SIGMA")

        fname = "param$(param_id)_iter$(iter)_sigma$(replace(string(SIGMA), "."=>"p")).png"
        savefig(fig, joinpath(OUT_DIR, fname))
        println("  ✓ → $(joinpath(OUT_DIR, fname))")
    end
end

NODE_COLORS  = [:steelblue, :firebrick, :seagreen, :darkorange,
                :mediumpurple, :saddlebrown]
ALPHA_BURNIN = 0.18f0
ALPHA_STOCH  = 0.38f0

# jld = joinpath(dataFolder, "lambda_dists_"*NOISE_TYPE*".jld2")
# if (isfile(jld))
#     @load jld lambda_inh lambda_act
# else
#     error("Lambda distribution not found.")
# end
# ============================================================
# MAIN LOOP: one figure per selected ParamID
# ============================================================

Threads.@threads for param_id in top_params
    for SIGMA in [0.001, 0.05]
        trajectories(param_id, params_data, lambda_indices,
                    racipe_thresholds, state_index_map, 1, false, SIGMA)
    end
end

println("\n✅ Done. Figures in $OUT_DIR")