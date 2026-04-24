"""
Script to run RACIPE from command line

Usage:
    julia scripts/run_racipe.jl data/TS.topo
    julia scripts/run_racipe.jl data/TS.topo --num_paras 5000 --threads 8
    julia scripts/run_racipe.jl data/*.topo --num_paras 5000
"""

using Pkg
Pkg.activate(".")

include("../src/RACIPErunner.jl")
using .RACIPErunner

# Parse command line arguments
function parse_args()
    args = ARGS
    
    if length(args) == 0
        println("""
        Usage: julia scripts/run_racipe.jl [OPTIONS] TOPO_FILE(S)
        
        Options:
          --num_paras N     Number of parameter sets (default: 10000)
          --threads N       Number of threads (default: 4)
          --keep_all        Keep all output files (default: keep only essentials)
          --help           Show this help message
        
        Examples:
          julia scripts/run_racipe.jl data/TS.topo
          julia scripts/run_racipe.jl data/TS.topo --num_paras 5000 --threads 8
          julia scripts/run_racipe.jl data/EMT.topo data/SCLC.topo
        """)
        exit(0)
    end
    
    # Default values
    num_paras = 10000
    threads = 4
    keep_only_essentials = true
    topo_files = String[]
    
    i = 1
    while i <= length(args)
        arg = args[i]
        
        if arg == "--help" || arg == "-h"
            println("Help message (see above)")
            exit(0)
        elseif arg == "--num_paras"
            i += 1
            num_paras = parse(Int, args[i])
        elseif arg == "--threads"
            i += 1
            threads = parse(Int, args[i])
        elseif arg == "--keep_all"
            keep_only_essentials = false
        elseif startswith(arg, "--")
            @warn "Unknown option: $arg"
        else
            # It's a file
            push!(topo_files, arg)
        end
        
        i += 1
    end
    
    return topo_files, num_paras, threads, keep_only_essentials
end

# Main execution
function main()
    topo_files, num_paras, threads, keep_only_essentials = parse_args()
    
    if isempty(topo_files)
        @error "No topology files specified"
        exit(1)
    end
    
    # Expand glob patterns if needed (e.g., data/*.topo)
    expanded_files = String[]
    for pattern in topo_files
        if occursin("*", pattern)
            matched = glob(pattern)
            append!(expanded_files, matched)
        else
            push!(expanded_files, pattern)
        end
    end
    
    # Check if any files found
    if isempty(expanded_files)
        @error "No matching topology files found"
        exit(1)
    end
    
    # Run RACIPE
    if length(expanded_files) == 1
        # Single file
        run_racipe(expanded_files[1], 
                  num_paras=num_paras, 
                  threads=threads,
                  keep_only_essentials=keep_only_essentials)
    else
        # Multiple files - batch mode
        run_racipe_batch(expanded_files, 
                        num_paras=num_paras, 
                        threads=threads,
                        keep_only_essentials=keep_only_essentials)
    end
end

# Run if executed as script
if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
