"""
Compare different noise types for lambda dynamics
Creates plots with mean trajectory and confidence bands
"""

using Pkg
Pkg.activate(".")

using Plots
using Statistics
using Random

ENV["GKSwstype"] = "nul"
gr(show=false)

sourceDir = "/Users/kishorehari/Desktop/PostDoc/Abhay_Lakshmi/RACIPEdata/"

include(sourceDir*"src/StochasticSimulations.jl")
using .StochasticSimulations

include(sourceDir*"src/RACIPEdata.jl")
using .RACIPEdata

include(sourceDir*"src/TS_ode.jl")

mkpath("lambda_comparison")

# ============================================================
# CONFIGURATION
# ============================================================

PRS_FILE = sourceDir*"data/TSSA.prs"
PARAM_FILE = sourceDir*"data/TSSA_parameters.dat"
SOLUTIONS_FILE = sourceDir*"data/TSSA_solution.dat"

PARAM_ID = 1
SIGMA = 0.01  # Fixed noise level
NUM_RUNS = 50  # Multiple runs to get mean ± std
TSPAN = (0.0, 1000.0)  # Long time like your image
DT = 0.01
SAVEAT = 1.0  # Coarse for long simulation

println("="^70)
println("LAMBDA NOISE TYPE COMPARISON")
println("="^70)
println("Parameter: $PARAM_ID")
println("sigma: $SIGMA")
println("Runs per noise type: $NUM_RUNS")
println("Time span: $TSPAN")

# ============================================================
# LOAD DATA
# ============================================================

prs = read_prs(PRS_FILE)
params_data = read_parameters(PARAM_FILE, prs)
solutions_data = read_solutions(SOLUTIONS_FILE, prs)

param_row = params_data.data[params_data.data.ParamID .== PARAM_ID, :]
param_vector = [param_row[1, Symbol(name)] for name in prs.names]

lambda_indices, max_lambdas, min_lambdas = get_lambda_indices_from_topology(prs.names)

# Get RACIPE ICs
sol_rows = solutions_data.data[solutions_data.data.ParamID .== PARAM_ID, :]
u0_racipe = [2^sol_rows[1, Symbol(node)] for node in NODE_NAMES]

println("\nlambda parameters:")
for (i, idx) in enumerate(lambda_indices)
    println("  [$(idx)] $(prs.names[idx]) = $(param_vector[idx])")
end

# ============================================================
# RUN SIMULATIONS FOR EACH NOISE TYPE
# ============================================================

noise_modes = ["Additive", "Multiplicative", "Lognormal", "Fluctuating"]
results = Dict()

for mode in noise_modes
    println("\nRunning $NUM_RUNS simulations with $mode noise...")
    
    # Store lambda matrices from all runs
    all_lambda_matrices = []
    all_times = []
    
    for run in 1:NUM_RUNS
        u0 = u0_racipe  # Same IC for fair comparison
        
        sol, lambda_mat, times = simulate_with_noise_tracked(
            ode_system!, u0, TSPAN, param_vector, lambda_indices,
            sigma=SIGMA, dt=DT, saveat=SAVEAT,
            max_lambdas=max_lambdas, noise_mode=mode
        )
        
        push!(all_lambda_matrices, lambda_mat)
        push!(all_times, times)
        
        if run % 10 == 0
            print(".")
        end
    end
    println(" Done!")
    
    # Compute mean and std across runs
    # All runs should have same time points
    common_times = all_times[1]
    n_timepoints = length(common_times)
    n_lambdas = size(all_lambda_matrices[1], 1)
    
    # Stack all runs: [n_lambdas × n_timepoints × n_runs]
    stacked = cat(all_lambda_matrices..., dims=3)
    
    # Calculate statistics across runs (dim=3)
    mean_lambda = mean(stacked, dims=3)[:, :, 1]  # [n_lambdas × n_timepoints]
    std_lambda = std(stacked, dims=3)[:, :, 1]
    
    results[mode] = (
        times = common_times,
        mean = mean_lambda,
        std = std_lambda,
        all_matrices = all_lambda_matrices
    )
end

# ============================================================
# PLOT 1: Comparison with Confidence Bands (Like Your Image)
# ============================================================

println("\nCreating comparison plots...")

colors = Dict(
    "Additive" => :blue,
    "Multiplicative" => :red,
    "Lognormal" => :green,
    "Fluctuating" => :purple
)

# Plot for each lambda parameter
for (lambda_idx, idx) in enumerate(lambda_indices)
    param_name = prs.names[idx]
    
    p = plot(
        xlabel="Time",
        ylabel="Lambda",
        title="$param_name: Noise Type Comparison (sigma=$SIGMA)",
        legend=:best,
        size=(1000, 600),
        linewidth=2
    )
    
    for mode in noise_modes
        times = results[mode].times
        mean_lambda = results[mode].mean[lambda_idx, :]
        std_lambda = results[mode].std[lambda_idx, :]
        
        # Plot mean with ±1 std ribbon
        plot!(p, times, mean_lambda,
              ribbon=std_lambda,
              label=mode,
              color=colors[mode],
              fillalpha=0.3,
              linewidth=2)
        
        # Add initial value line
        if mode == noise_modes[1]  # Only for first mode
            hline!([param_vector[idx]], 
                   linestyle=:dash, color=:black, 
                   alpha=0.5, label="Initial", linewidth=1)
        end
    end
    
    savefig(p, "lambda_comparison/$(param_name)_comparison.png")
    println("  ✓ Saved: $(param_name)_comparison.png")
end

# ============================================================
# PLOT 2: All Noise Types in Grid (Both Lambdas)
# ============================================================

p_grid = plot(layout=(length(lambda_indices), length(noise_modes)), 
              size=(400*length(noise_modes), 300*length(lambda_indices)))

for (row, lambda_idx) in enumerate(lambda_indices)
    param_name = prs.names[lambda_idx]
    
    for (col, mode) in enumerate(noise_modes)
        plot_idx = (row - 1) * length(noise_modes) + col
        
        times = results[mode].times
        mean_lambda = results[mode].mean[row, :]
        std_lambda = results[mode].std[row, :]
        
        plot!(p_grid[plot_idx], times, mean_lambda,
              ribbon=std_lambda,
              xlabel=row == length(lambda_indices) ? "Time" : "",
              ylabel=col == 1 ? "lambda" : "",
              title=mode,
              color=colors[mode],
              fillalpha=0.3,
              linewidth=2,
              legend=false)
        
        # Initial value
        hline!(p_grid[plot_idx], [param_vector[lambda_idx]], 
               linestyle=:dash, color=:black, alpha=0.5)
    end
end

plot!(p_grid, plot_title="lambda Dynamics: Noise Type Comparison")
savefig(p_grid, "lambda_comparison/grid_comparison.png")
println("  ✓ Saved: grid_comparison.png")

# ============================================================
# PLOT 3: Individual Trajectories + Mean (Like Your Image)
# ============================================================

for mode in noise_modes
    p_individual = plot(layout=(length(lambda_indices), 1), 
                       size=(1000, 400*length(lambda_indices)))
    
    for (lambda_idx, idx) in enumerate(lambda_indices)
        param_name = prs.names[idx]
        
        times = results[mode].times
        
        # Plot individual runs (faint)
        for lambda_mat in results[mode].all_matrices[1:min(20, end)]  # Max 20 for clarity
            plot!(p_individual[lambda_idx], times, lambda_mat[lambda_idx, :],
                  color=:gray,
                  alpha=0.2,
                  linewidth=0.5,
                  label="")
        end
        
        # Plot mean (bold black line like your image)
        mean_lambda = results[mode].mean[lambda_idx, :]
        std_lambda = results[mode].std[lambda_idx, :]
        
        plot!(p_individual[lambda_idx], times, mean_lambda,
              ribbon=std_lambda,
              color=:black,
              fillcolor=:gray,
              fillalpha=0.5,
              linewidth=2,
              label="Mean ± SD",
              xlabel=lambda_idx == length(lambda_indices) ? "Time" : "",
              ylabel="Lambda",
              title="$param_name ($mode noise)")
        
        # Initial value
        hline!(p_individual[lambda_idx], [param_vector[idx]], 
               linestyle=:dash, color=:red, alpha=0.5, linewidth=1)
    end
    
    savefig(p_individual, "lambda_comparison/$(mode)_individual_trajectories.png")
    println("  ✓ Saved: $(mode)_individual_trajectories.png")
end

# ============================================================
# PLOT 4: Statistical Summary
# ============================================================

# Variance over time for each noise type
p_variance = plot(layout=(length(lambda_indices), 1), 
                 size=(1000, 400*length(lambda_indices)))

for (lambda_idx, idx) in enumerate(lambda_indices)
    param_name = prs.names[idx]
    
    for mode in noise_modes
        times = results[mode].times
        std_lambda = results[mode].std[lambda_idx, :]
        variance = std_lambda.^2  # Variance
        
        plot!(p_variance[lambda_idx], times, variance,
              label=mode,
              color=colors[mode],
              linewidth=2,
              xlabel=lambda_idx == length(lambda_indices) ? "Time" : "",
              ylabel="Variance",
              title="$param_name: Variance Growth")
    end
    
    # Theoretical for additive: Var(t) = sigma²×t/dt
    if lambda_idx == 1
        theoretical_var = SIGMA^2 .* results["Additive"].times ./ DT
        plot!(p_variance[lambda_idx], results["Additive"].times, theoretical_var,
              linestyle=:dash, color=:black, 
              label="Theory (Additive)", linewidth=1)
    end
end

savefig(p_variance, "lambda_comparison/variance_comparison.png")
println("  ✓ Saved: variance_comparison.png")

# ============================================================
# PLOT 5: Mean Reversion Test (For Fluctuating)
# ============================================================

if "Fluctuating" in noise_modes
    p_reversion = plot(layout=(length(lambda_indices), 1),
                      size=(1000, 400*length(lambda_indices)))
    
    for (lambda_idx, idx) in enumerate(lambda_indices)
        param_name = prs.names[idx]
        original_value = param_vector[idx]
        
        # Fluctuating noise
        fluc_times = results["Fluctuating"].times
        fluc_mean = results["Fluctuating"].mean[lambda_idx, :]
        fluc_std = results["Fluctuating"].std[lambda_idx, :]
        
        plot!(p_reversion[lambda_idx], fluc_times, fluc_mean,
              ribbon=fluc_std,
              label="Fluctuating",
              color=:purple,
              fillalpha=0.3,
              linewidth=2)
        
        # Original value
        hline!(p_reversion[lambda_idx], [original_value],
               linestyle=:solid, color=:red, 
               label="Original value",
               linewidth=2)
        
        # Calculate distance from original over time
        distance = abs.(fluc_mean .- original_value)
        
        xlabel!(p_reversion[lambda_idx], "Time")
        ylabel!(p_reversion[lambda_idx], "lambda value")
        title!(p_reversion[lambda_idx], "$param_name: Mean Reversion")
    end
    
    savefig(p_reversion, "lambda_comparison/fluctuating_reversion.png")
    println("  ✓ Saved: fluctuating_reversion.png")
end

# ============================================================
# STATISTICS SUMMARY
# ============================================================

println("\n" * "="^70)
println("STATISTICS SUMMARY")
println("="^70)

for mode in noise_modes
    println("\n$mode Noise:")
    
    for (lambda_idx, idx) in enumerate(lambda_indices)
        param_name = prs.names[idx]
        
        mean_traj = results[mode].mean[lambda_idx, :]
        std_traj = results[mode].std[lambda_idx, :]
        
        # Statistics
        initial = mean_traj[1]
        final = mean_traj[end]
        avg = mean(mean_traj)
        max_std = maximum(std_traj)
        drift = abs(final - initial)
        
        println("  $param_name:")
        println("    Initial:    $(round(initial, digits=4))")
        println("    Final:      $(round(final, digits=4))")
        println("    Mean:       $(round(avg, digits=4))")
        println("    Max Std:    $(round(max_std, digits=4))")
        println("    Total Drift: $(round(drift, digits=4))")
    end
end

# ============================================================
# PLOT 6: Summary Comparison (Publication Style)
# ============================================================

# Like your attached image - one panel per lambda, comparing noise types
p_summary = plot(layout=(length(lambda_indices), 1),
                size=(1000, 500*length(lambda_indices)))

for (lambda_idx, idx) in enumerate(lambda_indices)
    param_name = prs.names[idx]
    
    for mode in noise_modes
        times = results[mode].times
        mean_lambda = results[mode].mean[lambda_idx, :]
        std_lambda = results[mode].std[lambda_idx, :]
        
        # Plot like your image: mean (solid line) + std (shaded ribbon)
        plot!(p_summary[lambda_idx], times, mean_lambda,
              ribbon=std_lambda,
              label=mode,
              color=colors[mode],
              fillalpha=0.3,
              linewidth=2.5,
              xlabel=lambda_idx == length(lambda_indices) ? "Time" : "",
              ylabel="Lambda",
              title=param_name)
    end
    
    # Original value reference
    hline!(p_summary[lambda_idx], [param_vector[idx]],
           linestyle=:dash, color=:black, alpha=0.5,
           linewidth=1, label="Initial")
end

savefig(p_summary, "lambda_comparison/noise_type_summary.png")
println("\n✓ Saved: noise_type_summary.png")

# ============================================================
# PLOT 7: Coefficient of Variation Over Time
# ============================================================

# CV = std/mean shows relative variability
p_cv = plot(layout=(length(lambda_indices), 1),
           size=(1000, 400*length(lambda_indices)))

for (lambda_idx, idx) in enumerate(lambda_indices)
    param_name = prs.names[idx]
    
    for mode in noise_modes
        times = results[mode].times
        mean_lambda = results[mode].mean[lambda_idx, :]
        std_lambda = results[mode].std[lambda_idx, :]
        
        # CV (avoid division by zero)
        cv = std_lambda ./ (abs.(mean_lambda) .+ 1e-10)
        
        plot!(p_cv[lambda_idx], times, cv,
              label=mode,
              color=colors[mode],
              linewidth=2,
              xlabel=lambda_idx == length(lambda_indices) ? "Time" : "",
              ylabel="CV (std/mean)",
              title="$param_name: Coefficient of Variation")
    end
end

savefig(p_cv, "lambda_comparison/cv_comparison.png")
println("✓ Saved: cv_comparison.png")

# ============================================================
# FINAL SUMMARY
# ============================================================

println("\n" * "="^70)
println("✅ ANALYSIS COMPLETE")
println("="^70)
println("\nGenerated plots in lambda_comparison/:")
println("  • [param]_comparison.png - Per-parameter comparison")
println("  • grid_comparison.png - All in 2×4 grid")
println("  • [mode]_individual_trajectories.png - Individual runs + mean")
println("  • variance_comparison.png - Variance growth")
println("  • fluctuating_reversion.png - Mean reversion test")
println("  • noise_type_summary.png - Publication-style summary")
println("  • cv_comparison.png - Coefficient of variation")