"""
Super quick lambda visualization - one plot with everything
"""

using Pkg
Pkg.activate(".")
sourceDir = "/Users/kishorehari/Desktop/PostDoc/Abhay_Lakshmi/RACIPEdata/"
include(sourceDir*"src/StochasticSimulations.jl")
using .StochasticSimulations
include(sourceDir*"src/TS_ode.jl")

using Plots
ENV["GKSwstype"] = "nul"
gr(show=false)

# Quick setup
params = [62.27, 67.03, 0.985, 0.702, 0.043, 0.013, 0.3, 44.80, 5.0, 4.0]
lambda_indices = [7, 10]
u0 = [50.0, 50.0]

# Run
sol, lambda_matrix, times = simulate_with_noise_tracked(
    ode_system!, u0, (0.0, 100.0), params, lambda_indices,
    σ=0.1, dt=0.1
)

# Plot everything in one figure
p = plot(layout=(2, 2), size=(1200, 800))

# Top left: Lambda trajectories
for i in 1:2
    plot!(p[1], times, lambda_matrix[i, :],
          label="lambda$i",
          linewidth=2)
end
title!(p[1], "lambda Trajectories")
xlabel!(p[1], "Time")

# Top right: Lambda distributions  
histogram!(p[2], lambda_matrix[1, :], label="lambda1", alpha=0.6)
histogram!(p[2], lambda_matrix[2, :], label="lambda2", alpha=0.6)
title!(p[2], "lambda Distributions")

# Bottom left: Node expressions
plot!(p[3], sol.t, sol[1, :], label="A", linewidth=2)
plot!(p[3], sol.t, sol[2, :], label="B", linewidth=2)
title!(p[3], "Node Expressions")
xlabel!(p[3], "Time")

# Bottom right: Lambda space trajectory
plot!(p[4], lambda_matrix[1, :], lambda_matrix[2, :],
      linewidth=2, alpha=0.7, legend=false)
scatter!(p[4], [lambda_matrix[1, 1]], [lambda_matrix[2, 1]], 
         markersize=8, color=:green, label="Start")
scatter!(p[4], [lambda_matrix[1, end]], [lambda_matrix[2, end]],
         markersize=8, color=:red, label="End")
xlabel!(p[4], "lambda1")
ylabel!(p[4], "lambda2")
title!(p[4], "Parameter Space")

savefig(p, "lambda_quick_summary.png")
println("✓ Saved: lambda_quick_summary.png")


noiseModes = ["Additive", "Multiplicative", "Lognormal", "Fluctuating"]
results = Dict()

for mode in noiseModes
    solM, lambda_mat, times = simulate_with_noise_tracked(
        ode_system!, u0, (0.0, 100.0), params, lambda_indices,
        σ=0.01, dt=0.1, noise_mode=mode
    )
    results[mode] = (solM, lambda_mat, times)
end

# Plot comparison
p = plot(layout=(2, 1), size=(1000, 600))

# Lambda 1 trajectories
for mode in noiseModes
    sol, lambda_mat, times = results[mode]
    plot!(p[1], times, lambda_mat[1, :],
          label="Noise mode=$mode",
          linewidth=2,
          alpha=0.7)
end
title!(p[1], "lambda1 Trajectories")
xlabel!(p[1], "Time")

# Lambda 2 trajectories
for mode in noiseModes
    sol, lambda_mat, times = results[mode]
    plot!(p[2], times, lambda_mat[2, :],
          label="Noise modes=$mode",
          linewidth=2,
          alpha=0.7)
end
title!(p[2], "lambda2 Trajectories")
xlabel!(p[2], "Time")

savefig(p, "lambda_comparison_sigmas.png")