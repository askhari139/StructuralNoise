sourceDir = "~/Desktop/PostDoc/Abhay_Lakshmi/RACIPEdata/"
include(sourceDir*"scripts/stochastic_setup.jl")

networks = ["TS", "DA", "TSSA", "TT", "TS4"]
cd("data")
for NETWORK in networks

    PRS_FILE = NETWORK*".prs"
    TOPO_FILE = NETWORK*".topo"
    PARAMETERS_FILE = NETWORK*"_parameters.dat"
    SOLUTIONS_FILE = NETWORK*"_solution.dat"
    prs = read_prs(PRS_FILE)
    topo = read_topo(TOPO_FILE)
    params_data = read_parameters(PARAMETERS_FILE, prs)
    solutions_data = read_solutions(SOLUTIONS_FILE, prs)
    NODE_NAMES = solutions_data.node_names
    racipe_means = get_mean_expression(solutions_data, weight_by_frequency=true)
    racipe_thresholds = [first(racipe_means[racipe_means.Node .== node, :MeanExpression]) 
                        for node in NODE_NAMES]
    attractors = identify_attractors(solutions_data; thresholds=racipe_thresholds)
    att_states = join.(keys(attractors), "_")
    df = DataFrame[]
    for state in keys(attractors)
        x = attractors[state]
        # println(unique(x["frequencies"]))
        balances = collect(values(x["balance_scores"]))
        parameters = x["param_ids"]
        state = sort([st for st in state])
        push!(df, DataFrame(Balances = balances, Parameters = parameters, State = join(state, "_")))
        # break
    end
    df = vcat(df...)
    df = sort(df, :State)
    CSV.write(NETWORK*"_attractors.csv", df)
end

