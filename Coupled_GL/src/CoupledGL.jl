module CoupledGL

using ..Utilities: periodic_time

const RESULTS_DIR = normpath(joinpath(@__DIR__, "..", "results"))

include("analytical_solutions/CoupledGLAnalytical.jl")
using .CoupledGLAnalytical
export CoupledGLAnalytical

include("analytical_solutions/CoupledGLResiduals.jl")
using .CoupledGLResiduals
export CoupledGLResiduals

include("solvers/solver.jl")
export solve_coupled_gl, solver_time_grid, solver_time_step

include("convergence.jl")
export max_relative_error_over_run, save_convergence_csv

export RESULTS_DIR, periodic_time

end
