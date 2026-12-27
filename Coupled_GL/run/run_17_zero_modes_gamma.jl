using FFTW
using LinearAlgebra
using Statistics
using GeneralizedSchrodingerResearch.CoupledGL.CoupledGLAnalytical

# Check the zero eigenvalue structure of the linearized operators and the
# gamma-independence of the polarization-oscillation frequency of the exact
# circular vector soliton family.

# ---- helper: Fourier differentiation matrices (same as run_14) -------------
function diff_matrices(N, dw)
    k = 2π .* fftfreq(N, 1/dw)
    D1 = zeros(ComplexF64, N, N); D2 = zeros(ComplexF64, N, N)
    e = zeros(ComplexF64, N)
    for j in 1:N
        fill!(e, 0.0); e[j] = 1.0; fe = fft(e)
        D1[:, j] = ifft(im .* k .* fe); D2[:, j] = ifft(-(k .^ 2) .* fe)
    end
    return D1, D2
end

function scalar_v_matrix(w, Y, a2, a0, γ)
    N = length(w); D1, D2 = diff_matrices(N, w[2]-w[1])
    A = a2 .* D2 .+ a0 .* Matrix{ComplexF64}(I, N, N)
    Y2 = Y .^ 2
    M = zeros(ComplexF64, 2N, 2N)
    M[1:N,1:N] = A + Diagonal(im*γ*(2/3).*Y2)
    M[1:N,N+1:2N] = Diagonal(im*γ*(1/3).*Y2)
    M[N+1:2N,N+1:2N] = conj.(A) + Diagonal(-im*γ*(2/3).*Y2)
    M[N+1:2N,1:N] = Diagonal(-im*γ*(1/3).*Y2)
    return M
end

c0=1.4; k=13.0; ω=5.0; β2=0.025; Ω_g=10.0; Δβ=25.0; γ=-0.014
L=1.0; N=512; w = collect(range(-c0*L, c0*L, length=N+1)[1:N])
args = ModelingArgs((c0=c0,k=k,ω=ω,β2=β2,Ω_g=Ω_g,w0=0.0,Tspan=(-L,L),Δβ=Δβ,γ=γ),
                    construct_dependent_args_for_bright)
η=args.eta; Y = args.A .* sech.(η .* w)
a2 = -im*β2*c0^2/2; a0 = im*β2*c0^2*η^2/2
M = scalar_v_matrix(w, Y, a2, a0, γ)
sv = svdvals(M)
println("scalar v-sector: smallest singular values: ", round.(sv[end-5:end], sigdigits=4))
println("   nullity(M) = ", count(<(1e-8), sv), " ; nullity(M^2) = ", count(<(1e-8), svdvals(M^2)))
println("   eigenvalues with |λ|<1e-6: ", count(<(1e-6), abs.(eigvals(M))))

# ---- gamma independence of the circular-family oscillation frequency ------
using GeneralizedSchrodingerResearch.CoupledGL: solve_coupled_gl

function period_for_gamma(γv; delta=0.05, zmax=4.0)
    Lw = 5.0; Tspan=(-Lw,Lw); dz=0.0022; dt=0.021
    N_T = round(Int,(Tspan[2]-Tspan[1])/dt); dT=(Tspan[2]-Tspan[1])/N_T
    a = ModelingArgs((c0=c0,k=k,ω=ω,β2=β2,Ω_g=Ω_g,w0=0.0,Tspan=Tspan,Δβ=Δβ,γ=γv,ψ0=π/2,θ=0.0),
                     construct_dependent_args_for_vector)
    u0 = T -> vector_u_solution(0.0, T, a)
    v0 = T -> vector_v_solution(0.0, T, a) * exp(1im*delta)
    δ_sim = a.δ - 1/c0
    zs=Float64[]; n1=Float64[]; E=Ref(0.0)
    function rec!(kk, zk, u, v)
        (kk-1) % 10 == 0 || return
        ρu=abs2.(u); ρv=abs2.(v); eu=dT*sum(ρu); ev=dT*sum(ρv)
        push!(zs, zk); push!(n1, (eu-ev)/(eu+ev)); E[] = eu+ev
    end
    solve_coupled_gl((0.0,zmax), Tspan, dz, N_T, u0, v0, Δβ, δ_sim, β2, 0.0, Ω_g, γv;
                     show_progress=false, store=false, on_step=rec!)
    zc=Float64[]
    for i in 2:length(zs)
        if n1[i-1]*n1[i] < 0
            push!(zc, zs[i-1] + (0-n1[i-1])*(zs[i]-zs[i-1])/(n1[i]-n1[i-1]))
        end
    end
    Ωpred = 2γv*a.eta*c0*E[]/9 * cos(delta)
    return (; E=E[], A=a.A, eta=a.eta, zc, period=length(zc)>=2 ? 2*mean(diff(zc)) : NaN,
            period_pred=2π/abs(Ωpred))
end

for γv in (-0.007, -0.014, -0.028)
    r = period_for_gamma(γv)
    println("γ=$γv: A=$(round(r.A, digits=3)), E=$(round(r.E, digits=3)), zero crossings=$(round.(r.zc, digits=3)), ",
            "period=$(round(r.period, digits=4)), predicted=$(round(r.period_pred, digits=4))")
end
