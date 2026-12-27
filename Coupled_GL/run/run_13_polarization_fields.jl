using GeneralizedSchrodingerResearch.CoupledGL: solve_coupled_gl, solver_time_grid, RESULTS_DIR
using GeneralizedSchrodingerResearch.CoupledGL.CoupledGLAnalytical
using Printf

# Field-resolved diagnostics of the polarization exchange for the bright-soliton
# initial condition u(0,T)=A sech(eta T) exp(-i omega T), v(0,T)=0.1 exp(i pi/4) u(0,T).
# Checks the exact global Stokes balance
#   dG1/dz = -(2 gamma/3) int S2 S3 dT,   G1 = int S1 dT,
# with S1 = |u|^2-|v|^2, S2 = 2 Re(u* v), S3 = 2 Im(u* v),
# and records the pulse shape (peak, width) and the degree of polarization.

const OUTDIR = joinpath(RESULTS_DIR, "paper")
mkpath(OUTDIR)

L=5.0; Tspan=(-L,L); zspan=(0.0,50.0); dz=0.0022; dt=0.021
N_T = round(Int,(Tspan[2]-Tspan[1])/dt); dT = (Tspan[2]-Tspan[1])/N_T
c0=1.4; k=13.0; ω=5.0; β2=0.025; Ω_g=10.0; w0=0.0; Δβ=25.0; γ_ref=-0.014

args = ModelingArgs((c0=c0,k=k,ω=ω,β2=β2,Ω_g=Ω_g,w0=w0,Tspan=Tspan,Δβ=Δβ,γ=γ_ref),
                    construct_dependent_args_for_bright)
u0(T) = bright_solution(0.0, T, args)
v0(T) = 0.1 * exp(1im * π/4) * u0(T)
δ_sim = args.δ - 1/c0

T = collect(solver_time_grid(Tspan, N_T, :periodic))

function diagnostics(γ; store_every=50)
    zs=Float64[]; G1=Float64[]; G2=Float64[]; G3=Float64[]; Q1=Float64[]; Q2=Float64[]
    peaku=Float64[]; peakv=Float64[]; tpeak=Float64[]; widthu=Float64[]
    ratio_abs=Float64[]; ratio_angle=Float64[]
    function rec!(kk, zk, u, v)
        (kk-1) % 25 == 0 || return
        ρu = abs2.(u); ρv = abs2.(v)
        s1 = ρu .- ρv; s2 = 2 .* real.(conj.(u) .* v); s3 = 2 .* imag.(conj.(u) .* v)
        push!(zs, zk)
        push!(G1, dT*sum(s1)); push!(G2, dT*sum(s2)); push!(G3, dT*sum(s3))
        push!(Q1, dT*sum(s2 .* s3)); push!(Q2, dT*sum(s1 .* s3))
        iu = argmax(ρu); iv = argmax(ρv)
        push!(peaku, abs(u[iu])); push!(peakv, abs(v[iv])); push!(tpeak, T[iu])
        tc = dT*sum(T .* ρu)/sum(ρu); varu = dT*sum((T .- tc).^2 .* ρu)/sum(ρu)
        push!(widthu, sqrt(max(varu, 0.0)))
        push!(ratio_abs, abs(v[iu])/abs(u[iu])); push!(ratio_angle, angle(v[iu]/u[iu]))
    end
    Tg, z, U, V = solve_coupled_gl(zspan, Tspan, dz, N_T, u0, v0, Δβ, δ_sim, β2, 0.0, Ω_g, γ;
                                   show_progress=false, store=true, store_every=store_every,
                                   on_step=rec!)
    return (; zdiag=zs, G1, G2, G3, Q1, Q2, peaku, peakv, tpeak, widthu, ratio_abs, ratio_angle,
            T=Tg, z=z, U=U, V=V)
end

for γ in (γ_ref, γ_ref/2)
    r = diagnostics(γ; store_every=(γ == γ_ref ? 50 : 100000))
    fn = joinpath(OUTDIR, @sprintf("field_diagnostics_gamma=%.4f.csv", γ))
    open(fn, "w") do io
        println(io, "z,G1,G2,G3,Q1,Q2,peak_u,peak_v,t_peak,width_u,ratio_abs,ratio_angle")
        for i in eachindex(r.zdiag)
            println(io, join((r.zdiag[i], r.G1[i], r.G2[i], r.G3[i], r.Q1[i], r.Q2[i],
                              r.peaku[i], r.peakv[i], r.tpeak[i], r.widthu[i],
                              r.ratio_abs[i], r.ratio_angle[i]), ","))
        end
    end
    # central-difference check of the exact Stokes identity
    z = r.zdiag; G1 = r.G1; Q1 = r.Q1
    errs = Float64[]; rels = Float64[]
    for i in 2:length(z)-1
        dG1 = (G1[i+1]-G1[i-1])/(z[i+1]-z[i-1])
        pred = -(2γ/3)*Q1[i]
        push!(errs, abs(dG1 - pred)/max(abs(pred), 1e-8))
    end
    println("γ = $γ: median relative error of dG1/dz = -(2γ/3)∫S2S3 dT : ",
            round(exp(sum(log.(errs))/length(errs)), sigdigits=3),
            "; max t_peak = ", round(maximum(abs.(r.tpeak)), digits=4),
            "; width range = ", round(minimum(r.widthu), digits=4), " .. ", round(maximum(r.widthu), digits=4))
    println("saved ", fn)

    if γ == γ_ref
        fn2 = joinpath(OUTDIR, "fields_gamma=gamma_ref.csv")
        open(fn2, "w") do io
            println(io, "z,T,Re_u,Im_u,Re_v,Im_v")
            for j in eachindex(r.z), i in eachindex(r.T)
                println(io, join((r.z[j], r.T[i], real(r.U[i,j]), imag(r.U[i,j]),
                                  real(r.V[i,j]), imag(r.V[i,j])), ","))
            end
        end
        println("saved ", fn2, "  size = ", size(r.U))
    end
end
