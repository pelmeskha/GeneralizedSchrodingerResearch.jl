using GeneralizedSchrodingerResearch.CoupledGL: max_relative_error_over_run
include(joinpath(@__DIR__, "case_setup.jl"))
for (name, f) in (("vector_linear", vector_linear_reference), ("vector_circular", vector_circular_reference))
    s = f()
    N_T = round(Int, (s.Tspan[2]-s.Tspan[1]) / 0.021)
    r = max_relative_error_over_run(s, 0.0022, N_T)
    println(name, ": N_T=", N_T, ", dz=0.0022, max relative error = ", round(r.max_relative_error_percent, sigdigits=3), " % (", round(r.runtime, digits=1), " s)")
end
