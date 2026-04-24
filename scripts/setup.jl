"""
Setup script with RACIPE check
"""

using Pkg

println("Setting up RACIPE analysis environment...")

# Activate environment
Pkg.activate(".")

# Add required packages
packages = [
    "DataFrames",
    "CSV",
    "Statistics",
    "Plots",
    "DifferentialEquations"
]

println("\n📦 Installing Julia packages...")
for pkg in packages
    println("  • $pkg")
    Pkg.add(pkg)
end

# Create directories
println("\n📁 Creating directories...")
for dir in ["data", "figures", "src", "results"]
    mkpath(dir)
    println("  ✓ $dir/")
end

# Check for RACIPE
println("\n🔍 Checking for RACIPE installation...")
try
    run(pipeline(`which racipemt`, stdout=devnull, stderr=devnull))
    println("  ✅ racipemt found in PATH")
    
    # Try to get version
    println("\n  Testing RACIPE...")
    try
        run(pipeline(`racipemt`, stdout=devnull, stderr=devnull))
        println("  ✅ RACIPE is working")
    catch
        # This is expected (racipemt returns error without arguments)
        println("  ✅ RACIPE executable found")
    end
catch
    println("  ⚠️  racipemt NOT found in PATH")
    println("\n  Please install RACIPE:")
    println("    https://github.com/simonhb1990/RACIPE")
    println("\n  Or add it to your PATH")
end

println("\n" * "="^60)
println("✅ Setup complete!")
println("="^60)
println("\nQuick start:")
println("  1. Place topology file in data/ directory")
println("  2. Run: julia scripts/quick_racipe.jl data/yourfile.topo")
println("  3. Or: julia scripts/racipe_workflow.jl data/yourfile.topo --full")
println("\nExamples:")
println("  julia scripts/quick_racipe.jl data/TS.topo")
println("  julia scripts/racipe_workflow.jl data/TS.topo --num_paras 5000")
println("  julia scripts/run_racipe.jl data/*.topo --threads 8")