using GeneralizedSchrodingerResearch.CoupledGL: solve_coupled_gl, RESULTS_DIR
using GeneralizedSchrodingerResearch.CoupledGL.CoupledGLAnalytical
using Printf

# Perturbation dynamics of exact vector solitons and stability of the scalar soliton.
#
# Experiment A: circular-polarization vector soliton with a small relative-phase offset
#   (psi0 = pi/2 + delta).  Theory (projected model + exact global Stokes balance):
#   the global Stokes vector rotates around S3 with angular velocity
#       Omega = (2 gamma eta c0 E / 9) n3,   n3 = sin(pi/2 + delta) = cos(delta).
#   Measured observable: n1(z) = (E_u - E_v)/(E_u + E_v) oscillates with period 2 pi / |Omega|.
#
# Experiment B: scalar bright soliton with a small v perturbation (linear stability test).

const OUTDIR = joinpath(RESULTS_DIR, "paper")
mkpath(OUTDIR)

# ---- narrow-pulse parameter set (same as bright_reference) ------------------
L = 5.0; Tspan = (-L, L); dz = 0.0022; dt = 0.021
N_T = round(Int, (Tspan[2]-Tspan[1])/dt); dT = (Tspan[2]-Tspan[1])/N_T
c0 = 1.4; k = 13.0; ω = 5.0; β2 = 0.025; Ω_g = 10.0; Δβ = 25.0; γ = -0.014; w0 = 0.0

# ---------- Experiment A ----------------------------------------------------
function circular_perturbation(delta, zmax)
    args = ModelingArgs((c0=c0,k=k,ω=ω,β2=β2,Ω_g=Ω_g,w0=w0,Tspan=Tspan,Δβ=Δβ,γ=γ,ψ0=π/2,θ=0.0),
                        construct_dependent_args_for_vector)
    u0(T) = vector_u_solution(0.0, T, args)
    v0(T) = vector_v_solution(0.0, T, args) * exp(1im*delta)
    δ_sim = args.δ - 1/c0
    zs = Float64[]; Eu = Float64[]; Ev = Float64[]
    n1 = Float64[]; n2 = Float64[]; n3 = Float64[]; deg = Float64[]
    function rec!(kk, zk, u, v)
        (kk-1) % 10 == 0 || return
        ρu = abs2.(u); ρv = abs2.(v)
        eu = dT*sum(ρu); ev = dT*sum(ρv)
        s1 = dT*sum(ρu .- ρv)
        Z  = dT*sum(conj.(u) .* v)      # S2 + i S3 = 2 Z
        s2 = 2*real(Z); s3 = 2*imag(Z); s0 = eu+ev
        push!(zs, zk); push!(Eu, eu); push!(Ev, ev)
        push!(n1, s1/s0); push!(n2, s2/s0); push!(n3, s3/s0)
        push!(deg, sqrt(s1^2+s2^2+s3^2)/s0)
    end
    solve_coupled_gl((0.0, zmax), Tspan, dz, N_T, u0, v0, Δβ, δ_sim, β2, 0.0, Ω_g, γ;
                     show_progress=false, store=false, on_step=rec!)
    return (; z=zs, Eu, Ev, n1, n2, n3, deg, args, E0=Eu[1]+Ev[1])
end

for delta in (0.05, 0.2)
    r = circular_perturbation(delta, 8.0)
    fn = joinpath(OUTDIR, @sprintf("circular_perturbed_delta=%.2f.csv", delta))
    open(fn, "w") do io
        println(io, "z,E_u,E_v,n1,n2,n3,degree")
        for i in eachindex(r.z)
            println(io, join((r.z[i], r.Eu[i], r.Ev[i], r.n1[i], r.n2[i], r.n3[i], r.deg[i]), ","))
        end
    end
    # zero crossings of n1 -> half period? n1 = r*sin(Omega z + phase) crosses zero twice per period,
    # so consecutive zero crossings are half a period.
    zc = Float64[]
    for i in 2:length(r.z)
        if r.n1[i-1]*r.n1[i] < 0
            push!(zc, r.z[i-1] + (0-r.n1[i-1])*(r.z[i]-r.z[i-1])/(r.n1[i]-r.n1[i-1]))
        end
    end
    periods = diff(zc)
    Ω_pred = (2γ*r.args.eta*c0*r.E0/9) * cos(delta)
    @printf("delta=%.2f: E0=%.4f eta=%.4f, Ω_pred=%+.5f (period %.4f), n1 zero crossings %s\n",
            delta, r.E0, r.args.eta, Ω_pred, 2π/abs(Ω_pred), string(round.(zc, digits=3)))
    println("         measured zero-crossing spacings: ", round.(periods, digits=4),
            "  (half period = ", round(π/abs(Ω_pred), digits=4), ")")
    println("         degree range: ", round(minimum(r.deg), digits=5), " .. ", round(maximum(r.deg), digits=5))
    println("saved ", fn)
end

# ---------- Experiment B: scalar soliton stability against v ----------------
function scalar_perturbation(eps, zmax)
    args = ModelingArgs((c0=c0,k=k,ω=ω,β2=β2,Ω_g=Ω_g,w0=w0,Tspan=Tspan,Δβ=Δβ,γ=γ),
                        construct_dependent_args_for_bright)
    u0(T) = bright_solution(0.0, T, args)
    v0(T) = eps * exp(1im*π/4) * u0(T)
    δ_sim = args.δ - 1/c0
    zs = Float64[]; Eu = Float64[]; Ev = Float64[]
    function rec!(kk, zk, u, v)
        (kk-1) % 10 == 0 || return
        push!(zs, zk); push!(Eu, dT*sum(abs2.(u))); push!(Ev, dT*sum(abs2.(v)))
    end
    solve_coupled_gl((0.0, zmax), Tspan, dz, N_T, u0, v0, Δβ, δ_sim, β2, 0.0, Ω_g, γ;
                     show_progress=false, store=false, on_step=rec!)
    return (; z=zs, Eu, Ev)
end

r = scalar_perturbation(0.01, 10.0)
fn = joinpath(OUTDIR, "scalar_v_perturbation_eps=0.01.csv")
open(fn, "w") do io
    println(io, "z,E_u,E_v")
    for i in eachindex(r.z)
        println(io, join((r.z[i], r.Eu[i], r.Ev[i]), ","))
    end
end
println("scalar+eps v: E_v(0) = $(r.Ev[1]), E_v range = ", round(minimum(r.Ev), sigdigits=4),
        " .. ", round(maximum(r.Ev), sigdigits=4), ", E_v(end) = ", round(r.Ev[end], sigdigits=4))
println("saved ", fn)
