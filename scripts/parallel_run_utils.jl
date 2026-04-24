using JLD2

"""
    run_parallel_shell(param_ids, noise_mode, param_type, num_sims, noise_levels, stability_class; 
                      max_parallel=4, log_dir="shell_logs")

Run multiple parameter IDs in parallel using shell background jobs
"""

function run_parallel_shell(param_ids::Vector{Int}, 
                           noise_mode::String,
                           network::String,
                           param_type::Symbol,
                           num_sims::Int,
                           noise_levels::Vector{Float64},
                           stability_class::Vector{Bool};
                           max_parallel::Int=4, 
                           log_dir::String="shell_logs")
    
    mkpath(log_dir)
    # precompile beforehand
    println("Precompiling packages (one-time overhead)...")
    precompile_cmd = `julia --project=. -e 'using Pkg; Pkg.precompile()'`
    run(precompile_cmd)
    println("✓ Precompilation complete\n")
    # Prepare arguments
    noise_levels_str = join(noise_levels, ",")
    stability_str = join([x ? "T" : "F" for x in stability_class], "")
    
    println("="^70)
    println("SHELL PARALLEL MODE")
    println("="^70)
    println("Running $(length(param_ids)) parameters")
    println("Max parallel jobs: $max_parallel")
    println("="^70)
    
    # Split into batches
    n_batches = ceil(Int, length(param_ids) / max_parallel)
    
    for batch_num in 1:n_batches
        batch_start = (batch_num - 1) * max_parallel + 1
        batch_end = min(batch_num * max_parallel, length(param_ids))
        batch_params = param_ids[batch_start:batch_end]
        
        println("\nBatch $batch_num/$n_batches: Processing parameters $(batch_params)")
        
        # Start background jobs
        processes = []
        for param_id in batch_params
            logfile = joinpath(log_dir, "param_$(param_id).log")
            
            # Build command
            cmd = ```
                julia --project=. --threads=1 
                scripts/3_analyze_single_parameter.jl 
                param-id=$(string(param_id)) 
                noise-mode=$(string(noise_mode))
                network=$network
                ```
                # Start in background, redirect output
            proc = run(pipeline(cmd, stdout=logfile, stderr=logfile), wait=false)
            push!(processes, (param_id, proc))
            
            try
                # Get process ID (cross-platform)
                pid = getpid(proc)
                println("  Started parameter $param_id (PID: $pid)")
            catch
                # Fallback if getpid doesn't work
                println("  Started parameter $param_id")
            end
        end
    
        # Wait for all jobs in this batch to complete
        println("\n  Waiting for batch to complete...")
        for (param_id, proc) in processes
            wait(proc)
            if success(proc)
                println("  ✓ Parameter $param_id completed")
            else
                @warn "  ✗ Parameter $param_id failed (check $log_dir/param_$(param_id).log)"
            end
        end
    end
end

function submit_slurm_job_array(param_ids, noise_mode, network, param_type, num_sims,
                               noise_levels, stability_class, log_dir;
                               deterministic::Bool = false, dataFolder::String = "data",
                                 resample::Bool = false,
                               cpus=1, mem="8G", time="2:00:00")
    
    mkpath(log_dir)
    
    # === PRECOMPILE ONCE ON LOGIN NODE ===
    println("Precompiling packages (one-time)...")
    run(`julia --project=. -e 'using Pkg; Pkg.precompile()'`)
    println("✓ Precompilation complete\n")
    
    # Create parameter ID mapping file
    param_file = log_dir*"/param_ids.txt"
    open(param_file, "w") do f
        for param_id in param_ids
            println(f, param_id)
        end
    end
    
    # Prepare arguments
    noise_levels_str = join(noise_levels, ",")
    stability_str = join([x ? "T" : "F" for x in stability_class], "")
    SCRIPT = "3_analyze_single_parameter.jl"
    if deterministic
        SCRIPT = "3_analyze_single_parameter_det.jl"
    end
    # Create job array script
    job_script = """
#!/bin/bash
#SBATCH --job-name=stoch_array
#SBATCH --output=$log_dir/param_%a.out
#SBATCH --error=$log_dir/param_%a.err
#SBATCH --array=1-$(length(param_ids))
#SBATCH --cpus-per-task=$cpus
#SBATCH --partition=ctbp
#SBATCH --mem=$mem
#SBATCH --time=$time

set -euo pipefail

cd $(pwd())

echo "=== STARTUP ==="
echo "Host:    \$(hostname)"
echo "PWD:     \$(pwd)"
echo "Task ID: \${SLURM_ARRAY_TASK_ID}"

PARAM_ID=\$(sed -n "\${SLURM_ARRAY_TASK_ID}p" $param_file)
echo "Param:   \${PARAM_ID}"
echo "Julia:   \$(which julia)"
echo "==============="

export RACIPE_SOURCE=$(pwd())

stdbuf -oL -eL julia --project=. --threads=$cpus \\
      scripts/$SCRIPT \\
      noise-mode=$noise_mode \\
      network=$network \\
      param-type=$(string(param_type)) \\
      num-sims=$(string(num_sims)) \\
      noise-levels=$noise_levels_str \\
      param-id=\${PARAM_ID} \\
      stability-class=$stability_str \\
      work-dir=$(joinpath(noise_mode, network)) \\
        resample=$(string(resample))
"""
    
    job_file = "$log_dir/submit_array.sh"
    open(job_file, "w") do f
        write(f, job_script)
    end
    
    # Submit job array
    run(`sbatch $job_file`)
    
    println("✓ Submitted job array with $(length(param_ids)) tasks")
    println("Monitor with: squeue -u \$USER")
end

function run_parallel_cluster(param_ids::Vector{Int}, 
                           noise_mode::String,
                           param_type::Symbol,
                           num_sims::Int,
                           noise_levels::Vector{Float64},
                           stability_class::Vector{Bool};
                           log_dir::String="cluster_logs")
    mkpath(log_dir)
    noise_levels_str = join(noise_levels, ",")
    stability_str = join([x ? "T" : "F" for x in stability_class], "")
    for param_id in param_ids
        cmd = ```
                julia --project=. --threads=1 
                scripts/3_analyze_single_parameter.jl 
                param-id=$(string(param_id))
                ```
        job_script = """
#!/bin/bash
#SBATCH --nodes=1
#SBATCH --job-name=param_$(param_id)
#SBATCH --output=cluster_logs/param_$(param_id).out
#SBATCH --error=cluster_logs/param_$(param_id).err
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=2:00:00

cd $(pwd())
$(cmd)
"""
            
        # Write job script
        job_file = "cluster_logs/submit_$(param_id).sh"
        open(job_file, "w") do f
            write(f, job_script)
        end
        
        # Submit job
        run(`sbatch $job_file`)
        println("  Submitted parameter $param_id ($param_type)")
        
        # Small delay to avoid overwhelming scheduler
        sleep(0.1)
    end
    println("\n✓ Submitted $(length(param_ids)) jobs")
    println("Monitor with: squeue -u \$USER")
    println("Check logs in: cluster_logs/")
    println("\nTo collect results after jobs finish, run:")
    println("  julia --project=. scripts/collect_results.jl $net")
end

