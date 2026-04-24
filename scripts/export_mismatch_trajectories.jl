using JSON
using DataFrames
using CSV
using Statistics
using Random
using Plots

sourceDir = get(ENV, "RACIPE_SOURCE", pwd()) * "/"
y1 = @elapsed include(sourceDir * "/scripts/stochastic_setup.jl")
println("Loading libraries took $(round(y1, digits=2)) seconds.")
include(sourceDir * "scripts/parse_args.jl")
include(sourceDir * "scripts/config_utils.jl")

args = parse_named_args(defaults=Dict(
    "work-root" => "Deterministic",
    "network" => "TS",
    "noise-types" => "Additive,Jumping,Extreme",
    "top-n" => "6",
    "per-noise" => "2",
    "num-sims" => "6",
    "tmax" => "300.0",
    "saveat" => "1.0",
    "seed" => "123",
    "param-id" => "0",
    "noise-type" => "",
    "noise-level" => "-1.0",
    "state" => "",
    "out-dir" => "Deterministic/trajectory_mismatch_cases"
))

WORK_ROOT = get_arg(args, "work-root", "Deterministic")
NETWORK = get_arg(args, "network", "TS")
NOISE_TYPES = get_arg(args, "noise-types", ["Additive", "Jumping", "Extreme"], type=Vector{String})
TOP_N = get_arg(args, "top-n", 6, type=Int)
PER_NOISE = get_arg(args, "per-noise", 2, type=Int)
NUM_SIMS = get_arg(args, "num-sims", 6, type=Int)
TMAX = get_arg(args, "tmax", 300.0, type=Float64)
SAVEAT = get_arg(args, "saveat", 1.0, type=Float64)
SEED = get_arg(args, "seed", 123, type=Int)
PARAM_ID_FILTER = get_arg(args, "param-id", 0, type=Int)
NOISE_TYPE_FILTER = get_arg(args, "noise-type", "")
NOISE_LEVEL_FILTER = get_arg(args, "noise-level", -1.0, type=Float64)
STATE_FILTER = get_arg(args, "state", "")
OUT_DIR = get_arg(args, "out-dir", "Deterministic/trajectory_mismatch_cases")

mkpath(OUT_DIR)

float_match(x, y; atol=1e-8) = isapprox(Float64(x), Float64(y); atol=atol)

function normalize_state_string(x)
    s = string(x)
    s = replace(s, "[" => "(")
    s = replace(s, "]" => ")")
    return s
end

function state_slug(state)
    s = normalize_state_string(state)
    s = replace(s, "(" => "")
    s = replace(s, ")" => "")
    s = replace(s, ", " => "_")
    s = replace(s, "," => "_")
    s = replace(s, " " => "")
    return s
end

function state_to_tuple(state)
    s = normalize_state_string(state)
    s = replace(s, "(" => "")
    s = replace(s, ")" => "")
    vals = parse.(Int, split(s, ","))
    return Tuple(vals)
end

function tuple_to_state_string(t::Tuple)
    return "(" * join(collect(t), ", ") * ")"
end

function build_state_maps(n_nodes::Int)
    all_states = collect(Iterators.product(fill(0:1, n_nodes)...))
    labels = [tuple_to_state_string(Tuple(state)) for state in all_states]
    label_to_index = Dict(labels[i] => i - 1 for i in eachindex(labels))
    index_to_label = Dict(i - 1 => labels[i] for i in eachindex(labels))
    return label_to_index, index_to_label
end

function add_missing_states(df::DataFrame, value_col::Symbol)
    if nrow(df) == 0
        return df
    end

    all_params = unique(select(df, :ParamID, :ParamType, :NoiseLevel))
    all_states = unique(select(df, :State))
    skeleton = crossjoin(all_params, all_states)
    merged = leftjoin(skeleton, df, on=[:ParamID, :ParamType, :NoiseLevel, :State])
    if :Iteration in names(merged)
        replace!(merged.Iteration, missing => 0)
    end
    replace!(merged[!, value_col], missing => 0.0)
    return merged
end

function summarise_results(noise_type::String, network::String)
    stoch_file = joinpath(WORK_ROOT, noise_type, network, "results", "all_parameters_results.csv")
    det_file = joinpath(WORK_ROOT, noise_type, network, "results_det", "all_parameters_results.csv")
    isfile(stoch_file) || error("Missing stochastic results file: $stoch_file")
    isfile(det_file) || error("Missing deterministic results file: $det_file")

    stoch_raw = CSV.read(stoch_file, DataFrame)
    det_raw = CSV.read(det_file, DataFrame)
    stoch_raw.State = normalize_state_string.(stoch_raw.State)
    det_raw.State = normalize_state_string.(det_raw.State)

    stoch = combine(
        groupby(stoch_raw, [:ParamID, :ParamType, :NoiseLevel, :State]),
        :MRT => mean => :MRT_stochastic
    )
    det = combine(
        groupby(det_raw, [:ParamID, :ParamType, :NoiseLevel, :State]),
        :MRT => mean => :MRT_deterministic
    )
 
    stoch = add_missing_states(stoch, :MRT_stochastic)
    det = add_missing_states(det, :MRT_deterministic)
    merged = outerjoin(stoch, det, on=[:ParamID, :ParamType, :NoiseLevel, :State])
    replace!(merged.MRT_stochastic, missing => 0.0)
    replace!(merged.MRT_deterministic, missing => 0.0)
    merged[!, :NoiseType] = fill(noise_type, nrow(merged))
    merged[!, :AbsDiff] = abs.(merged.MRT_deterministic .- merged.MRT_stochastic)
    return merged, det_raw
end

function select_cases(summary_df::DataFrame)
    case_summary = combine(
        groupby(summary_df, [:NoiseType, :ParamID, :ParamType, :NoiseLevel]),
        :AbsDiff => sum => :TotalAbsDiff,
        :AbsDiff => maximum => :MaxStateAbsDiff
    )

    lead_states = combine(
        groupby(summary_df, [:NoiseType, :ParamID, :ParamType, :NoiseLevel])
    ) do sdf
        idx = argmax(sdf.AbsDiff)
        DataFrame(
            LeadState = sdf.State[idx],
            StochasticMRT = sdf.MRT_stochastic[idx],
            DeterministicMRT = sdf.MRT_deterministic[idx]
        )
    end

    cases = leftjoin(case_summary, lead_states, on=[:NoiseType, :ParamID, :ParamType, :NoiseLevel])
    filter!(:NoiseLevel => x -> x > 0.0, cases)

    if PARAM_ID_FILTER > 0
        filter!(:ParamID => ==(PARAM_ID_FILTER), cases)
    end
    if !isempty(NOISE_TYPE_FILTER)
        filter!(:NoiseType => ==(NOISE_TYPE_FILTER), cases)
    end
    if NOISE_LEVEL_FILTER >= 0.0
        filter!(:NoiseLevel => x -> float_match(x, NOISE_LEVEL_FILTER), cases)
    end
    if !isempty(STATE_FILTER)
        filter!(:LeadState => ==(STATE_FILTER), cases)
    end

    sort!(cases, [:TotalAbsDiff, :MaxStateAbsDiff], rev=true)
    if nrow(cases) == 0
        return cases
    end

    if PARAM_ID_FILTER > 0 || !isempty(NOISE_TYPE_FILTER) || NOISE_LEVEL_FILTER >= 0.0 || !isempty(STATE_FILTER)
        return first(cases, min(TOP_N, nrow(cases)))
    end

    selected_parts = DataFrame[]
    for nt in NOISE_TYPES
        subset = cases[cases.NoiseType .== nt, :]
        if nrow(subset) == 0
            continue
        end
        push!(selected_parts, first(subset, min(PER_NOISE, nrow(subset))))
    end
    if isempty(selected_parts)
        return first(cases, min(TOP_N, nrow(cases)))
    end
    selected = vcat(selected_parts...)
    return first(selected, min(TOP_N, nrow(selected)))
end

function load_model_context(network::String, work_dir::String)
    param_file = joinpath(work_dir, "selected_parameters.jld2")
    job_file = joinpath(work_dir, "job_config.jld2")
    param_data = load_parameter_config(param_file)
    job_config = load_job_config(job_file)

    cd("data")
    prs = read_prs(network * ".prs")
    params_data = read_parameters(network * "_parameters.dat", prs)
    solutions_data = read_solutions(network * "_solution.dat", prs)
    include(sourceDir * "src/" * network * "_ode.jl")
    cd("..")

    return (
        prs = prs,
        params_data = params_data,
        solutions_data = solutions_data,
        node_names = param_data["node_names"],
        lambda_indices = param_data["lambda_indices"],
        max_lambdas = param_data["max_lambdas"],
        min_lambdas = param_data["min_lambdas"],
        thresholds = param_data["racipe_thresholds"],
        noise_levels = job_config["noise_levels"]
    )
end

function get_param_vector(prs, params_data, param_id::Int)
    param_row = params_data.data[params_data.data.ParamID .== param_id, :]
    nrow(param_row) > 0 || error("Parameter $param_id not found in parameters table")
    return [param_row[1, Symbol(name)] for name in prs.names], param_row
end

function get_u0_list(solutions_data, node_names, param_id::Int, num_sims::Int, param_row, prs)
    u0_list = Vector{Vector{Float64}}()
    for row in eachrow(solutions_data.data[solutions_data.data.ParamID .== param_id, :])
        push!(u0_list, [2.0^row[Symbol(node)] for node in node_names])
    end

    if isempty(u0_list)
        upper_limits = [param_row[1, Symbol("Prod_of_" * node)] / param_row[1, Symbol("Deg_of_" * node)] for node in node_names]
        rand_mat = rand(num_sims, length(node_names))
        u0_list = [rand_mat[i, :] .* upper_limits for i in 1:size(rand_mat, 1)]
    end

    if length(u0_list) < num_sims
        u0_list = u0_list[mod1.(1:num_sims, length(u0_list))]
    else
        u0_list = u0_list[1:num_sims]
    end
    return u0_list
end

function get_representative_det_params(det_raw::DataFrame, prs, base_params::Vector{Float64}, case_row::DataFrameRow)
    subset = det_raw[(det_raw.ParamID .== case_row.ParamID) .&
                     (abs.(det_raw.NoiseLevel .- case_row.NoiseLevel) .< 1e-8), :]
    nrow(subset) > 0 || error("No deterministic rows found for ParamID=$(case_row.ParamID), NoiseLevel=$(case_row.NoiseLevel)")

    state_rows = subset[subset.State .== case_row.LeadState, :]
    nrow(state_rows) > 0 || error("No deterministic rows found for lead state $(case_row.LeadState)")
    mean_mrt = mean(state_rows.MRT)
    idx = argmin(abs.(state_rows.MRT .- mean_mrt))
    rep_iter = state_rows.Iteration[idx]

    rep_rows = subset[subset.Iteration .== rep_iter, :]
    nrow(rep_rows) > 0 || error("No deterministic rows found for representative iteration")
    rep_row = rep_rows[1, :]

    lambda_cols = filter(name -> startswith(String(name), "lambda_"), names(rep_rows))
    det_params = copy(base_params)
    for col in lambda_cols
        param_name = replace(String(col), "lambda_" => "")
        p_idx = findfirst(==(param_name), prs.names)
        p_idx === nothing && continue
        det_params[p_idx] = Float64(rep_row[col])
    end
    return det_params, rep_iter
end

function add_discrete_state_columns!(df::DataFrame, node_names::Vector{String}, thresholds::Vector{Float64})
    labels = Vector{String}(undef, nrow(df))
    indices = Vector{Int}(undef, nrow(df))
    label_to_index, _ = build_state_maps(length(node_names))

    for i in 1:nrow(df)
        state_vals = Int[]
        for (j, node) in enumerate(node_names)
            push!(state_vals, df[i, Symbol(node)] > thresholds[j] ? 1 : 0)
        end
        label = tuple_to_state_string(Tuple(state_vals))
        labels[i] = label
        indices[i] = label_to_index[label]
    end

    df[!, :DiscreteState] = labels
    df[!, :StateIndex] = indices
    return df
end

function write_case_outputs(case_dir::String, case_row::DataFrameRow, stoch_df::DataFrame, det_df::DataFrame, rep_iter::Int)
    stoch_file = joinpath(case_dir, "stochastic_trajectories.csv")
    det_file = joinpath(case_dir, "deterministic_trajectories.csv")
    CSV.write(stoch_file, stoch_df)
    CSV.write(det_file, det_df)

    meta_df = DataFrame(
        NoiseType = [case_row.NoiseType],
        ParamID = [case_row.ParamID],
        ParamType = [case_row.ParamType],
        NoiseLevel = [case_row.NoiseLevel],
        LeadState = [case_row.LeadState],
        StochasticMRT = [case_row.StochasticMRT],
        DeterministicMRT = [case_row.DeterministicMRT],
        TotalAbsDiff = [case_row.TotalAbsDiff],
        MaxStateAbsDiff = [case_row.MaxStateAbsDiff],
        RepresentativeIteration = [rep_iter]
    )
    CSV.write(joinpath(case_dir, "case_summary.csv"), meta_df)
end

function plot_mode_trajectories(df::DataFrame, node_names::Vector{String}, thresholds::Vector{Float64}, title_text::String)
    p = plot(title=title_text, xlabel="Time", ylabel="Expression", legend=:outertopright)
    colors = palette(:Dark2_8)
    for (j, node) in enumerate(node_names)
        color = colors[mod1(j, length(colors))]
        sim_ids = unique(df.SimID)
        first_line = true
        for sim_id in sim_ids
            sub = df[df.SimID .== sim_id, :]
            plot!(
                p, sub.Time, sub[!, Symbol(node)];
                color=color,
                alpha=0.35,
                linewidth=1.2,
                label=first_line ? node : ""
            )
            first_line = false
        end
        hline!(p, [thresholds[j]]; color=color, linestyle=:dash, alpha=0.8, label="")
    end
    return p
end

function plot_discrete_states(df::DataFrame, node_names::Vector{String}, title_text::String)
    _, index_to_label = build_state_maps(length(node_names))
    yticks_vals = sort(collect(keys(index_to_label)))
    yticks_lbls = [index_to_label[i] for i in yticks_vals]

    p = plot(title=title_text, xlabel="Time", ylabel="Discrete State", legend=false)
    sim_ids = unique(df.SimID)
    for (k, sim_id) in enumerate(sim_ids)
        sub = df[df.SimID .== sim_id, :]
        plot!(
            p, sub.Time, sub.StateIndex;
            linewidth=1.4,
            alpha=0.55,
            label="",
            color=palette(:tab10)[mod1(k, 10)]
        )
    end
    plot!(p, yticks=(yticks_vals, yticks_lbls))
    return p
end

function create_case_plot(case_row::DataFrameRow, stoch_df::DataFrame, det_df::DataFrame, node_names::Vector{String}, thresholds::Vector{Float64}, case_dir::String)
    title_stub = "$(case_row.NoiseType) | Param $(case_row.ParamID) | noise=$(case_row.NoiseLevel)"
    p1 = plot_mode_trajectories(stoch_df, node_names, thresholds, "Stochastic: " * title_stub)
    p2 = plot_mode_trajectories(det_df, node_names, thresholds, "Deterministic: " * title_stub)
    p3 = plot_discrete_states(stoch_df, node_names, "Stochastic discrete states")
    p4 = plot_discrete_states(det_df, node_names, "Deterministic discrete states")

    full_title = "Lead state $(case_row.LeadState) | MRT stoch=$(round(case_row.StochasticMRT, digits=3)) | MRT det=$(round(case_row.DeterministicMRT, digits=3))"
    plt = plot(p1, p2, p3, p4; layout=(2, 2), size=(1400, 900), plot_title=full_title)
    savefig(plt, joinpath(case_dir, "trajectory_comparison.png"))
end

println("=" ^ 70)
println("Ranking deterministic-vs-stochastic MRT mismatch cases")
println("=" ^ 70)

summary_tables = DataFrame[]
det_raw_tables = Dict{String, DataFrame}()
for noise_type in NOISE_TYPES
    merged, det_raw = summarise_results(noise_type, NETWORK)
    push!(summary_tables, merged)
    det_raw_tables[noise_type] = det_raw
end

summary_df = vcat(summary_tables...)
cases = select_cases(summary_df)
nrow(cases) > 0 || error("No mismatch cases matched the requested filters")

CSV.write(joinpath(OUT_DIR, "selected_cases.csv"), cases)
println("Selected $(nrow(cases)) cases. Summary written to $(joinpath(OUT_DIR, "selected_cases.csv"))")

model_cache = Dict{String, Any}()
Random.seed!(SEED)

for case_row in eachrow(cases)
    noise_type = case_row.NoiseType
    work_dir = joinpath(WORK_ROOT, noise_type, NETWORK)
    if !haskey(model_cache, noise_type)
        model_cache[noise_type] = load_model_context(NETWORK, work_dir)
    end
    ctx = model_cache[noise_type]

    base_params, param_row = get_param_vector(ctx.prs, ctx.params_data, case_row.ParamID)
    u0_list = get_u0_list(ctx.solutions_data, ctx.node_names, case_row.ParamID, NUM_SIMS, param_row, ctx.prs)
    det_params, rep_iter = get_representative_det_params(det_raw_tables[noise_type], ctx.prs, base_params, case_row)

    stoch_results, stoch_df = run_multiple_stochastic_simulations(
        ode_system!,
        base_params,
        ctx.prs.names,
        ctx.lambda_indices,
        ctx.node_names;
        num_sims=NUM_SIMS,
        tspan=(0.0, TMAX),
        sigma=case_row.NoiseLevel,
        u0List=u0_list,
        racipe_thresholds=ctx.thresholds,
        max_lambdas=ctx.max_lambdas,
        min_lambdas=ctx.min_lambdas,
        noise_mode=noise_type,
        saveat=SAVEAT,
        seed=SEED,
        getSolutions=true
    )

    det_results, det_df = run_multiple_stochastic_simulations(
        ode_system!,
        det_params,
        ctx.prs.names,
        ctx.lambda_indices,
        ctx.node_names;
        num_sims=NUM_SIMS,
        tspan=(0.0, TMAX),
        sigma=0.0,
        u0List=u0_list,
        racipe_thresholds=ctx.thresholds,
        max_lambdas=ctx.max_lambdas,
        min_lambdas=ctx.min_lambdas,
        noise_mode=noise_type,
        saveat=SAVEAT,
        seed=SEED,
        getSolutions=true
    )

    add_discrete_state_columns!(stoch_df, ctx.node_names, ctx.thresholds)
    add_discrete_state_columns!(det_df, ctx.node_names, ctx.thresholds)
    stoch_df[!, :Mode] = fill("Stochastic", nrow(stoch_df))
    det_df[!, :Mode] = fill("Deterministic", nrow(det_df))

    case_name = "$(noise_type)_param$(case_row.ParamID)_noise$(replace(string(case_row.NoiseLevel), "." => "p"))_state$(state_slug(case_row.LeadState))"
    case_dir = joinpath(OUT_DIR, case_name)
    mkpath(case_dir)

    write_case_outputs(case_dir, case_row, stoch_df, det_df, rep_iter)
    create_case_plot(case_row, stoch_df, det_df, ctx.node_names, ctx.thresholds, case_dir)
    println("Wrote trajectories for $case_name")
end

println("=" ^ 70)
println("Finished exporting mismatch trajectories")
println("=" ^ 70)
