using GeneralizedSchrodingerResearch.CoupledGL: solve_coupled_gl, RESULTS_DIR
using GeneralizedSchrodingerResearch.CoupledGL.CoupledGLAnalytical
using Printf

# Birefringence-sign test.
# The model of Eq. (1) has the same sign of i Delta_beta/2 in both components
# (Delta_beta_v = +Delta_beta).  The standard birefringent pair has opposite
# signs (Delta_beta_v = -Delta_beta).  Both are run from the same initial data.
#
# Case 1: u = exact bright soliton, v = 0.1 exp(i pi/4) u     (energy exchange)
# Case 2: exact circular-polarization vector soliton (psi0 = pi/2)            (stationary at sigma=+1)
#
# Outputs: E_u(z), E_v(z), n1,n2,n3(z) for sigma=+1 and sigma=-1.

const OUTDIR = joinpath(RESULTS_DIR, "paper")
mkpath(OUTDIR)

L = 5.0; Tspan = (-L, L); dz = 0.0022; dt = 0.021
N_T = round(Int, (Tspan[2]-Tspan[1])/dt); dT = (Tspan[2]-Tspan[1])/N_T
c0 = 1.4; k = 13.0; ω = 5.0; β2 = 0.025; Ω_g = 10.0; Δβ = 25.0; γ = -0.014; w0 = 0.0

args_b = ModelingArgs((c0=c0,k=k,ω=ω,β2=β2,Ω_g=Ω_g,w0=w0,Tspan=Tspan,Δβ=Δβ,γ=γ),
                      construct_dependent_args_for_bright)
args_c = ModelingArgs((c0=c0,k=k,ω=ω,β2=β2,Ω_g=Ω_g,w0=w0,Tspan=Tspan,Δβ=Δβ,γ=γ,ψ0=π/2,θ=0.0),
                      construct_dependent_args_for_vector)

δ_sim = args_b.δ - 1/c0

function run_case(case, sgn; zmax=50.0)
    if case === :exchange
        u0 = T -> bright_solution(0.0, T, args_b)
        v0 = T -> 0.1 * exp(1im*π/4) * bright_solution(0.0, T, args_b)
    else
        u0 = T -> vector_u_solution(0.0, T, args_c)
        v0 = T -> vector_v_solution(0.0, T, args_c)
    end
    Δβ_v = sgn * Δβ
    zs = Float64[]; Eu = Float64[]; Ev = Float64[]; n1 = Float64[]; n2 = Float64[]; n3 = Float64[]
    function rec!(kk, zk, u, v)
        (kk-1) % 25 == 0 || return
        ρu = abs2.(u); ρv = abs2.(v)
        eu = dT*sum(ρu); ev = dT*sum(ρv); s0 = eu + ev
        s1 = dT*sum(ρu .- ρv)
        Z  = dT*sum(conj.(u) .* v)
        push!(zs, zk); push!(Eu, eu); push!(Ev, ev)
        push!(n1, s1/s0); push!(n2, 2real(Z)/s0); push!(n3, 2imag(Z)/s0)
    end
    solve_coupled_gl((0.0, zmax), Tspan, dz, N_T, u0, v0, Δβ, δ_sim, β2, 0.0, Ω_g, γ;
                     show_progress=false, store=false, on_step=rec!, Δβ_v=Δβ_v)
    return (; z=zs, Eu, Ev, n1, n2, n3)
end

for case in (:exchange, :circular)
    for sgn in (+1, -1)
        r = run_case(case, sgn; zmax=(case === :exchange ? 50.0 : 2.0))
        tag = sgn > 0 ? "plus" : "minus"
        fn = joinpath(OUTDIR, "birefringence_$(case)_$(tag).csv")
        open(fn, "w") do io
            println(io, "z,E_u,E_v,n1,n2,n3")
            for i in eachindex(r.z)
                println(io, join((r.z[i], r.Eu[i], r.Ev[i], r.n1[i], r.n2[i], r.n3[i]), ","))
            end
        end
        println("$(case), sigma=$(sgn>0 ? "+" : "-"): E_u range [$(round(minimum(r.Eu), digits=4)), $(round(maximum(r.Eu), digits=4))], ",
                "E_v range [$(round(minimum(r.Ev), digits=4)), $(round(maximum(r.Ev), digits=4))], ",
                "n1 range [$(round(minimum(r.n1), digits=4)), $(round(maximum(r.n1), digits=4))], ",
                "n2 range [$(round(minimum(r.n2), digits=4)), $(round(maximum(r.n2), digits=4))], ",
                "n3 range [$(round(minimum(r.n3), digits=4)), $(round(maximum(r.n3), digits=4))]")
        println("   saved ", fn)
    end
end
