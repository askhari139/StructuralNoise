# RACIPE Stochastic Simulation Pipeline

A Julia pipeline for studying how structural (parameter-level) noise in fold-change (λ) parameters affects gene regulatory network (GRN) motifs. The central question is whether conformational noise — modeled as stochastic perturbations to λ — can drive state transitions and alter phenotypic distributions in deterministically stable systems.

---

## Repository Layout

```
.
├── data/                        # RACIPE outputs per network (generated at runtime)
│   ├── <NETWORK>.prs
│   ├── <NETWORK>.topo
│   ├── <NETWORK>_parameters.dat
│   └── <NETWORK>_solution.dat
├── src/
│   ├── RACIPEdata.jl            # RACIPE file parsers and attractor analysis
│   ├── RACIPErunner.jl          # Wrapper to run the external `racipemt` binary
│   ├── ODEgenerator.jl          # Auto-generates Julia ODE functions from .topo/.prs
│   ├── StochasticSimulations.jl # Core stochastic simulation engine
│   ├── simulate_racipe_resampled.jl  # Deterministic resampling analysis
│   ├── TS_ode.jl                # Pre-generated ODE for Toggle Switch
│   ├── TSSA_ode.jl              # Pre-generated ODE for TS with self-activation
│   ├── TT_ode.jl                # Pre-generated ODE for Toggle Triad
│   └── TS4_ode.jl               # Pre-generated ODE for 4-node toggle network
└── scripts/
    ├── 0_run_all.jl             # Master orchestration (full pipeline)
    ├── 0_run_existing.jl        # Submit stochastic jobs for already-selected params
    ├── 0_run_stochastic_sims.jl # Older standalone orchestration script
    ├── 1_select_parameters.jl   # Step 1: select RACIPE parameter sets
    ├── 2_submit_jobs.jl         # Step 2: submit per-parameter analysis jobs
    ├── 3_analyze_single_parameter.jl      # Worker: stochastic λ-noise analysis
    ├── 3_analyze_single_parameter_det.jl  # Worker: deterministic resampled analysis
    ├── 4_collect_results.jl     # Step 3: combine per-parameter CSVs
    ├── 5_plot_results.jl        # Step 4: generate summary plots
    ├── det_resample_run.jl      # Driver: genome-wide deterministic resampling
    ├── det_resample_single.jl   # Worker: single-param deterministic resampling
    ├── det_resample_collect.jl  # Collector for deterministic resampling results
    ├── export_mismatch_trajectories.jl  # Identify and visualise stoch/det mismatches
    ├── export2.jl               # Visualise burnin + stochastic trajectories
    ├── getAttractorData.jl      # Batch attractor classification across networks
    ├── analyze_racipe.jl        # Standalone RACIPE exploratory analysis
    ├── monitor_and_collect.jl   # Background job monitor + auto-collect
    ├── parallel_run_utils.jl    # SLURM array and shell-parallel submission helpers
    ├── parse_args.jl            # CLI argument parser (key=value format)
    ├── config_utils.jl          # JLD2-based config save/load helpers
    ├── stochastic_setup.jl      # Environment setup and module loading
    └── discord_notifier.jl      # Discord webhook notifications for HPC jobs
```

---

## Supported Noise Modes

| Mode | Description |
|---|---|
| `Additive` | λ(t+1) = λ(t) + σ·ε |
| `Multiplicative` | λ(t+1) = λ(t)·(1 + σ·ε) |
| `Fluctuating` | λ(t) = λ₀ + σ·ε (stationary, mean-reverting) |
| `Jumping` | λ(t+1) = λ(t) ± σ (binary step) |
| `Extreme` | λ(t+1) = λ(t) ± 1 (maximal disruption) |

---

## Pipelines

### Pipeline 1 — Full Stochastic Noise Pipeline

The primary pipeline. Runs RACIPE parameter selection, submits per-parameter stochastic simulations across noise levels, monitors completion, and collects results.

```bash
# Set environment variable pointing to repo root
export RACIPE_SOURCE=/path/to/repo

julia --project=. scripts/0_run_all.jl \
    networks=TS,TSSA,TT \
    noise-modes=Additive,Jumping,Extreme \
    max-params=100 \
    stability-class=TTTF \      # T/F flags for mono/bi/tri/tetrastable
    num-sims=25 \
    noise-levels=0.0,0.001,0.005,0.01,0.05,0.1 \
    run-mode=parallel \
    num-threads=120 \
    poll-interval=300
```

**Steps executed internally:**
1. `1_select_parameters.jl` — samples balanced parameter sets per stability class
2. `2_submit_jobs.jl` — submits a SLURM job array (or shell-parallel jobs locally)
3. Each array task runs `3_analyze_single_parameter.jl`
4. `monitor_and_collect.jl` polls until all tasks finish, then calls
5. `4_collect_results.jl` → `5_plot_results.jl`

**Output structure:**
```
<noise_mode>/<network>/
├── selected_parameters.jld2
├── job_config.jld2
├── results/
│   ├── param_<ID>.csv           # MRT, RelativeMRT, switches per param
│   ├── param_<ID>_transitions.csv
│   └── all_parameters_results.csv
└── figures/
    └── summary/
        ├── bistable_relative_mrt.png
        ├── comparison_mrt.png
        └── ...
```

---

### Pipeline 2 — Deterministic-then-Stochastic (Two-Phase)

Runs a deterministic phase first (λ resampled from stationary distributions per noise level), renames output folders, then reruns the stochastic phase on the same parameter sets.

```bash
julia --project=. scripts/0_run_all.jl \
    networks=TS \
    noise-modes=Additive,Jumping,Extreme \
    max-params=100 \
    stability-class=TTTF \
    deterministic=true \         # run det phase first
    resample=true \              # resample λ for stochastic phase
    run-mode=parallel \
    num-threads=120 \
    poll-interval=300
```

After the deterministic phase, results are renamed to `results_det/` and `figures_det/`, and the stochastic jobs are submitted automatically.

---

### Pipeline 3 — Stochastic Jobs Only (Re-use Existing Parameter Selection)

When parameter selection has already been done and you only need to (re)submit simulation jobs:

```bash
julia --project=. scripts/0_run_existing.jl \
    networks=TS \
    noise-modes=Additive,Jumping,Extreme \
    max-params=100 \
    stability-class=TTTF \
    run-mode=parallel \
    num-threads=120 \
    poll-interval=300
```

Skips step 1 entirely; reads the existing `selected_parameters.jld2` and submits jobs directly.

---

### Pipeline 4 — Deterministic Resampling (Genome-Wide)

For all ~10,000 RACIPE parameter sets: resample λ from the noise-induced stationary distribution at each σ level, then run 100 deterministic ODE simulations per set. Used to compute noise-shifted steady-state distributions.

```bash
julia --project=. scripts/det_resample_run.jl \
    network=TS \
    sigma-values=0.0,0.001,0.005,0.01,0.05,0.1 \
    num-sims=100 \
    tspan=0.0,1000.0 \
    work-dir=det_resample/TS \
    resample=true \
    mem=4G \
    time=1:00:00 \
    poll-interval=300
```

Individual workers run via `det_resample_single.jl`. The driver monitors completion and collects outputs into `det_resample/<network>/all_results.csv`.

**Note:** SLURM `MaxArraySize` is detected automatically; large job arrays are split into chunks of ≤1000.

---

### Pipeline 5 — Collect and Plot Only

If jobs are already complete and you just want to re-run collection/plotting:

```bash
julia --project=. scripts/0_run_all.jl \
    networks=TS \
    noise-modes=Additive \
    collect-only=true
```

Or call the scripts directly:

```bash
julia --project=. scripts/4_collect_results.jl work-dir=Additive/TS
julia --project=. scripts/5_plot_results.jl    work-dir=Additive/TS
```

---

### Pipeline 6 — Status Check

Inspect the completion state of all (network, noise-mode) combinations without running anything:

```bash
julia --project=. scripts/0_run_all.jl \
    networks=TS,TSSA,TT \
    noise-modes=Additive,Jumping,Extreme \
    status=true
```

Prints a table showing results found vs. expected for each combination.

---

### Pipeline 7 — Trajectory Visualisation (Mismatch Cases)

Identifies parameter sets where stochastic and deterministic MRT diverge most, reruns trajectories for those cases, and produces comparison plots.

```bash
julia --project=. scripts/export_mismatch_trajectories.jl \
    work-root=Deterministic \
    network=TS \
    noise-types=Additive,Jumping,Extreme \
    top-n=6 \
    per-noise=2 \
    num-sims=6 \
    tmax=300.0
```

Output is written to `Deterministic/trajectory_mismatch_cases/`.

---

### Pipeline 8 — Burnin + Stochastic Trajectory Export

Visualises a deterministic burnin phase followed by stochastic divergence, for top parameter sets ranked by MRT spread at a given σ:

```bash
julia --project=. scripts/export2.jl \
    network=TS \
    work-dir=Uniform/Additive/TS \
    out-dir=figures/burnin_trajectories \
    sigma=0.005 \
    top-n=5 \
    t-burnin=500.0 \
    t-stoch=500.0 \
    n-ics=50 \
    noise-type=Additive
```

---

### Pipeline 9 — Attractor Classification Across Networks

Batch script to classify attractor structures (monostable, bistable, tristable, tetrastable) for a list of networks and write balance scores to CSV:

```bash
julia --project=. scripts/getAttractorData.jl
```

Edit `networks` list inside the script to target different motifs. Outputs `<NETWORK>_attractors.csv` per network.

---

## Key Arguments Reference

| Argument | Default | Description |
|---|---|---|
| `networks` | `TS` | Comma-separated network names |
| `noise-modes` | `Additive` | Comma-separated noise modes |
| `max-params` | `10` | Parameter sets per stability class |
| `stability-class` | `TTFF` | T/F flags: mono/bi/tri/tetrastable |
| `num-sims` | `25` | Simulations per parameter per noise level |
| `noise-levels` | `0.0,0.001,...,0.1` | σ values to sweep |
| `run-mode` | `parallel` | `serial` or `parallel` |
| `num-threads` | `4` | Threads / SLURM CPUs per task |
| `deterministic` | `false` | Run det phase before stochastic |
| `resample` | `true` | Resample λ from stationary distribution |
| `poll-interval` | `900` | Monitor polling interval (seconds) |
| `max-wait` | `86400` | Monitor timeout (seconds) |
| `collect-only` | `false` | Skip simulation, collect existing results |
| `status` | `true/false` | Print status table and exit |

---

## Environment

- Set `RACIPE_SOURCE` to the repository root before running any script.
- Set `DISCORD_WEBHOOK` to receive job status notifications (optional).
- SLURM partition is hard-coded to `ctbp`; edit `parallel_run_utils.jl` to change.
- Scratch path convention: `/scratch/a.hari/RACIPEdata/` (set via working directory).

---

## Notes on Files

- `config_utils.jl` handles all JLD2 serialisation for pipeline configs. The `migrate_json_to_jld2()` helper can convert old JSON configs from earlier pipeline versions.
- `stochastic_setup.jl` must be `include`d first in any worker script — it activates the project and loads all modules.
- Lambda distributions for the deterministic resampling pipeline (Pipeline 2) are pre-computed and cached as `data/lambda_dists_<noise_mode>.jld2`.
- Worker scripts (`3_*.jl`, `det_resample_single.jl`) are designed to be idempotent: re-running an already-completed parameter simply overwrites its output CSV.
