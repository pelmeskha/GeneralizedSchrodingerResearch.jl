using GeneralizedSchrodingerResearch.CoupledGL.CoupledGLAnalytical
include(joinpath(@__DIR__, "case_setup.jl"))
for (name, f) in [("tanh", tanh_reference), ("sn", sn_reference), ("bright", bright_reference),
                  ("vector_linear", vector_linear_reference), ("vector_circular", vector_circular_reference)]
    s = f()
    a = s.args
    println("== ", name, " ==")
    keys_all = (keys(a.independent)..., keys(a.dependent)...)
    for k in (:c0,:k,:ω,:β2,:Ω_g,:w0,:Δβ,:γ,:δ,:g,:mu,:I1,:A,:eta,:kappa,:kp,:ψ0,:θ)
        if k in keys_all
            println("  ", k, " = ", getproperty(a, k))
        end
    end
    if :kp in keys_all
        println("  m = 1 - kp^2 = ", 1 - a.kp^2)
    end
end
