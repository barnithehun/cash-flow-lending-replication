########################## MODEL PART OF THE REPLICATION PACKAGE ##########################
# Solves the model and makes all model tables and figures. Run from this folder, with N parallel processes:
#     julia --project=. -p N run_all.jl
# The data moments are read from ../Data/output/ (calib_targets.csv, liquidation_by_size.csv).

using Distributed

@everywhere begin
    cd($(@__DIR__))
    include("model.jl")
    include("functions/equilibrium.jl")
    include("equilibria.jl")
    BLAS.set_num_threads(1)
end

mkpath("output/equilibria")
pmap(solve_baseline, sort(collect(keys(baseline_jobs()))))
pmap(solve_ge, sort(collect(keys(ge_jobs()))))

include("functions/accounting.jl")
include("tables.jl")
include("figures.jl")
