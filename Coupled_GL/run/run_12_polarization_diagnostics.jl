using GeneralizedSchrodingerResearch.CoupledGL: solve_coupled_gl, RESULTS_DIR
using GeneralizedSchrodingerResearch.CoupledGL.CoupledGLAnalytical
using Printf

# Polarization-resolved diagnostics of the two-component energy exchange.
# Initial condition: exact bright soliton in u and v = 0.1 exp(i pi/4) u.
# Parameters coincide with the bright-soliton reference (Fig. 11 of the draft):
#   c0=1.4, k=13, omega=5, beta2=0.025, Omega_g=10, Delta_beta=25, gamma_ref=-0.014.
# The simulation is carried out in the frame where the pulse stays centered:
#   delta -> delta - 1/c0.

const OUTDIR = joinpath(RESULTS_DIR, "paper")
mkpath(OUTDIR)

L     = 5.0
Tspan = (-L, L)
zspan = (0.0, 50.0)
dz    = 0.0022
dt    = 0.021
N_T   = round(Int, (Tspan[2] - Tspan[1]) / dt)
dT    = (Tspan[2] - Tspan[1]) / N_T

c0     = 1.4
k      = 13.0
ω      = 5.0
β2     = 0.025
Ω_g    = 10.0
w0     = 0.0
Δβ     = 25.0
γ_ref  = -0.014

args = ModelingArgs(
    (c0=c0, k=k, ω=ω, β2=β2, Ω_g=Ω_g, w0=w0, Tspan=Tspan, Δβ=Δβ, γ=γ_ref),
    construct_dependent_args_for_bright,
)
println("η = $(args.eta), A = $(args.A), δ = $(args.δ), ξ1/(β2 c0^2) = ", (β2*ω^2 - 2ω/c0 + 2k - Δβ)/(β2*c0^2))

u0(T) = bright_solution(0.0, T, args)
v0(T) = 0.1 * exp(1im * π/4) * u0(T)

δ_sim = args.δ - 1/c0
g     = 0.0
γ_values = [0.0, γ_ref/2, γ_ref, 2γ_ref]
stride = 25   # record every 0.055 in z

"""
Integrate the projecting (collective-coordinate) model
    du/dz = -(γ K/9) (1-u^2) sin(2Δ),   dΔ/dz = -(2γ K/9) u sin^2 Δ
with K = η c0 E_tot, starting from (u0, Δ0).  Returns (z, u, Δ).
"""
function reduced_model(zmax, u_init, Δ_init, γ, K; nz=4000)
    f(u, Δ) = ( -(γ*K/9)*(1 - u^2)*sin(2Δ), -(2γ*K/9)*u*sin(Δ)^2 )
    zs = collect(range(0.0, zmax, length=nz+1))
    h = zs[2] - zs[1]
    u = u_init; Δ = Δ_init
    us = zeros(length(zs)); Ds = zeros(length(zs))
    us[1] = u; Ds[1] = Δ
    for i in 2:length(zs)
        k1 = f(u, Δ); k2 = f(u + h/2*k1[1], Δ + h/2*k1[2])
        k3 = f(u + h/2*k2[1], Δ + h/2*k2[2]); k4 = f(u + h*k3[1], Δ + h*k3[2])
        u  += h/6*(k1[1] + 2k2[1] + 2k3[1] + k4[1])
        Δ  += h/6*(k1[2] + 2k2[2] + 2k3[2] + k4[2])
        us[i] = u; Ds[i] = Δ
    end
    return zs, us, Ds
end

function run_case(γ)
    zs = Float64[]; Eu = Float64[]; Ev = Float64[]
    n1 = Float64[]; n2 = Float64[]; n3 = Float64[]; deg = Float64[]
    function record!(kk, zk, u, v)
        (kk - 1) % stride == 0 || return
        ρu = abs2.(u); ρv = abs2.(v)
        eu = dT * sum(ρu); ev = dT * sum(ρv)
        s1 = dT * sum(ρu .- ρv)
        Z  = dT * sum(conj.(u) .* v)      # S2 + i S3 = 2 Z
        s2 = 2 * real(Z); s3 = 2 * imag(Z)
        s0 = eu + ev
        push!(zs, zk); push!(Eu, eu); push!(Ev, ev)
        push!(n1, s1/s0); push!(n2, s2/s0); push!(n3, s3/s0)
        push!(deg, sqrt(s1^2 + s2^2 + s3^2)/s0)
        return
    end
    solve_coupled_gl(zspan, Tspan, dz, N_T, u0, v0, Δβ, δ_sim, β2, g, Ω_g, γ;
                     show_progress=false, store=false, on_step=record!)
    return (z=zs, Eu=Eu, Ev=Ev, n1=n1, n2=n2, n3=n3, deg=deg)
end

results = Dict{Float64, Any}()
for γ in γ_values
    t0 = time()
    r = run_case(γ)
    results[γ] = r
    println("γ = $γ: E_u(0) = $(round(r.Eu[1], digits=4)), E_u(end) = $(round(r.Eu[end], digits=4)), ",
            "E_v(end) = $(round(r.Ev[end], digits=4)), min(E_u) = $(round(minimum(r.Eu), digits=4)), ",
            "deg ∈ [$(round(minimum(r.deg), digits=3)), $(round(maximum(r.deg), digits=3))], ",
            "$(round(time()-t0, digits=1)) s")
end

# Save CSV: one file per gamma
for γ in γ_values
    r = results[γ]
    fn = joinpath(OUTDIR, @sprintf("polarization_gamma=%.4f.csv", γ))
    open(fn, "w") do io
        println(io, "z,E_u,E_v,n1,n2,n3,degree")
        for i in eachindex(r.z)
            println(io, join((r.z[i], r.Eu[i], r.Ev[i], r.n1[i], r.n2[i], r.n3[i], r.deg[i]), ","))
        end
    end
    println("saved ", fn)
end

# Reduced model comparison for the gamma where the exchange is clean (gamma_ref)
let γ = γ_ref, r = results[γ_ref]
    Etot = r.Eu[1] + r.Ev[1]
    K = args.eta * c0 * Etot
    u_init = r.n1[1]
    Δ_init = atan(r.n3[1], r.n2[1])
    zr, ur, Δr = reduced_model(zspan[2], u_init, Δ_init, γ, K)
    fn = joinpath(OUTDIR, "reduced_model_gamma=gamma_ref.csv")
    open(fn, "w") do io
        println(io, "z,u,Delta")
        for i in eachindex(zr)
            println(io, join((zr[i], ur[i], Δr[i]), ","))
        end
    end
    println("reduced model: K = $(K), u_init = $(u_init), Delta_init = $(Δ_init) -> ", fn)
    # compare zero crossings of u from measured n1
    zc_meas = Float64[]
    for i in 2:length(r.z)
        if r.n1[i-1] * r.n1[i] < 0
            push!(zc_meas, r.z[i-1] + (0 - r.n1[i-1]) * (r.z[i]-r.z[i-1])/(r.n1[i]-r.n1[i-1]))
        end
    end
    zc_red = Float64[]
    for i in 2:length(zr)
        if ur[i-1] * ur[i] < 0
            push!(zc_red, zr[i-1] + (0 - ur[i-1]) * (zr[i]-zr[i-1])/(ur[i]-ur[i-1]))
        end
    end
    println("zero crossings measured: ", round.(zc_meas, digits=3))
    println("zero crossings reduced : ", round.(zc_red, digits=3))
end
println("Done. Results in ", OUTDIR)
