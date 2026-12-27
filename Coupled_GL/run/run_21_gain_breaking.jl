using GeneralizedSchrodingerResearch.CoupledGL: solve_coupled_gl, RESULTS_DIR
using GeneralizedSchrodingerResearch.CoupledGL.CoupledGLAnalytical
using Printf

# Breaking of the global circular-Stokes conservation by gain.
# Initial condition: bright soliton in u and v = 0.1 exp(i pi/4) u (exchange IC).
# For each constant gain g the run goes to z = 20; G0, G3 and n1 are recorded at z = 20.
# Output: Coupled_GL/results/paper/gain_breaking.csv

const OUTDIR = joinpath(RESULTS_DIR, "paper")
mkpath(OUTDIR)

L = 5.0; Tspan = (-L, L); dz = 0.0022; dt = 0.021
N_T = round(Int, (Tspan[2]-Tspan[1])/dt); dT = (Tspan[2]-Tspan[1])/N_T
c0 = 1.4; k = 13.0; ω = 5.0; β2 = 0.025; Ω_g = 10.0; Δβ = 25.0; γ = -0.014

args = ModelingArgs((c0=c0,k=k,ω=ω,β2=β2,Ω_g=Ω_g,w0=0.0,Tspan=Tspan,Δβ=Δβ,γ=γ),
                    construct_dependent_args_for_bright)
u0(T) = bright_solution(0.0, T, args)
v0(T) = 0.1 * exp(1im*π/4) * u0(T)
δ_sim = args.δ - 1/c0

function run_gain(g; zmax=20.0)
    zs = Float64[]; G0 = Float64[]; G1 = Float64[]; G3 = Float64[]
    function rec!(kk, zk, u, v)
        (kk-1) % 50 == 0 || return
        s0 = abs2.(u) .+ abs2.(v)
        Z = dT * sum(conj.(u) .* v)
        push!(zs, zk); push!(G0, dT*sum(s0))
        push!(G1, dT*sum(abs2.(u) .- abs2.(v))); push!(G3, 2imag(Z))
    end
    solve_coupled_gl((0.0, zmax), Tspan, dz, N_T, u0, v0, Δβ, δ_sim, β2, g, Ω_g, γ;
                     show_progress=false, store=false, on_step=rec!)
    return (; z=zs, G0, G1, G3)
end

rows = []
for g in (0.0, 0.005, 0.01, 0.02)
    r = run_gain(g)
    n3 = r.G3[end] / r.G0[end]
    n1 = r.G1[end] / r.G0[end]
    push!(rows, (g, r.G0[end], n3, n1))
    @printf("g = %.3f: G0(20) = %.4f, n3(20) = %.5f, n1(20) = %.4f\n", g, r.G0[end], n3, n1)
end

fn = joinpath(OUTDIR, "gain_breaking.csv")
open(fn, "w") do io
    println(io, "g,G0_z20,n3_z20,n1_z20")
    for r in rows
        println(io, join(r, ","))
    end
end
println("saved ", fn)
