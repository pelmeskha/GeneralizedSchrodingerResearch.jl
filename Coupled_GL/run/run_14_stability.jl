using FFTW
using LinearAlgebra
using GeneralizedSchrodingerResearch.CoupledGL.CoupledGLAnalytical
using GeneralizedSchrodingerResearch.CoupledGL: RESULTS_DIR
using Printf

# Linear stability (spectral/BdG) of the exact bright solitons of the coupled GL
# equation in the conservative (g=0) limit.
#
# Comoving frame: w = z - c0 t, carrier e^{i(k z - omega t)} factored out.
# Perturbations (p, p*, q, q*) evolve as  d/dz (p,p*,q,q*) = M (p,p*,q,q*).
# The 4N x 4N matrix M is assembled with Fourier differentiation matrices.

const OUTDIR = joinpath(RESULTS_DIR, "paper")
mkpath(OUTDIR)

function diff_matrices(N, dw)
    k = 2π .* fftfreq(N, 1/dw)
    D1 = zeros(ComplexF64, N, N)
    D2 = zeros(ComplexF64, N, N)
    e = zeros(ComplexF64, N)
    for j in 1:N
        fill!(e, 0.0); e[j] = 1.0
        fe = fft(e)
        D1[:, j] = ifft(im .* k .* fe)
        D2[:, j] = ifft(-(k .^ 2) .* fe)
    end
    return D1, D2, k
end

function build_operator(w, Y, Q, ψ0, a2, a0, γ)
    N = length(w)
    dw = w[2] - w[1]
    D1, D2, _ = diff_matrices(N, dw)
    A = a2 .* D2 .+ a0 .* Matrix{ComplexF64}(I, N, N)
    Ac = conj.(A)
    I_N = Matrix{ComplexF64}(I, N, N)

    Y2 = Y .^ 2; Q2 = Q .^ 2; YQ = Y .* Q
    cp = sp = sp2 = 0.0
    # coefficient fields
    cpp   = im*γ .* (2 .* Y2 .+ (2/3) .* Q2)        # p
    cppr  = im*γ .* (Y2 .+ (1/3) .* Q2 .* exp(2im*ψ0))  # p*
    cpq   = im*γ .* ((4/3) .* YQ .* cos(ψ0))        # q
    cpqr  = im*γ .* ((2/3) .* YQ .* exp(im*ψ0))     # q*
    cqq   = im*γ .* (2 .* Q2 .+ (2/3) .* Y2)        # q
    cqqr  = im*γ .* (Q2 .* exp(2im*ψ0) .+ (1/3) .* Y2)  # q*
    cqp   = cpq                                      # p
    cqpr  = cpqr                                     # p*

    M = zeros(ComplexF64, 4N, 4N)
    d(v) = Diagonal(v)
    r1 = 1:N; r2 = N+1:2N; r3 = 2N+1:3N; r4 = 3N+1:4N
    # p row:  A p + cpp p + cppr p* + cpq q + cpqr q*
    M[r1, r1] = A + d(cpp)
    M[r1, r2] = d(cppr)
    M[r1, r3] = d(cpq)
    M[r1, r4] = d(cpqr)
    # q row:  A q + cqq q + cqqr q* + cqp p + cqpr p*
    M[r3, r3] = A + d(cqq)
    M[r3, r4] = d(cqqr)
    M[r3, r1] = d(cqp)
    M[r3, r2] = d(cqpr)
    # p* row: conj of p row
    M[r2, r2] = Ac + d(conj.(cpp))
    M[r2, r1] = d(conj.(cppr))
    M[r2, r4] = d(conj.(cpq))
    M[r2, r3] = d(conj.(cpqr))
    # q* row: conj of q row
    M[r4, r4] = Ac + d(conj.(cqq))
    M[r4, r3] = d(conj.(cqqr))
    M[r4, r2] = d(conj.(cqp))
    M[r4, r1] = d(conj.(cqpr))
    return M
end

function build_scalar_v_operator(w, Y, a2, a0, γ)
    N = length(w)
    dw = w[2] - w[1]
    D1, D2, _ = diff_matrices(N, dw)
    A = a2 .* D2 .+ a0 .* Matrix{ComplexF64}(I, N, N)
    Ac = conj.(A)
    Y2 = Y .^ 2
    M = zeros(ComplexF64, 2N, 2N)
    r1 = 1:N; r2 = N+1:2N
    # q_z = A q + iγ(2/3 Y²)q + iγ(1/3 Y²) q*
    M[r1, r1] = A + Diagonal(im*γ .* (2/3) .* Y2)
    M[r1, r2] = Diagonal(im*γ .* (1/3) .* Y2)
    # q*_z
    M[r2, r2] = Ac + Diagonal(-im*γ .* (2/3) .* Y2)
    M[r2, r1] = Diagonal(-im*γ .* (1/3) .* Y2)
    return M
end

function report(label, M, gamma)
    vals = eigvals(M)
    order = sortperm(abs.(real.(vals)), rev=true)
    println("\n== $label ==")
    println("matrix size = ", size(M))
    println("max Re λ = ", maximum(real.(vals)))
    println("top 10 by Re:")
    for i in order[1:10]
        @printf("   λ = %+.6f %+.6fi   |λ| = %.6f\n", real(vals[i]), imag(vals[i]), abs(vals[i]))
    end
    # near-zero modes
    near0 = sort(vals, by=abs)[1:8]
    println("smallest |λ|: ", [round(v, digits=5) for v in near0])
    return vals
end

function save_spectrum(name, vals)
    fn = joinpath(OUTDIR, "spectrum_" * name * ".csv")
    open(fn, "w") do io
        println(io, "re,im")
        for v in vals
            println(io, join((real(v), imag(v)), ","))
        end
    end
    println("saved ", fn)
end

# ---- parameters of the vector references -----------------------------------
c0 = 1.4; k = 13.52; ω = 1.5; β2 = 0.027; Ω_g = 66.0; Δβ = 25.0; γ = -0.07
L = 10.0
Wdom = c0 * L               # w period half-length: w in [-c0 L, c0 L)
N = 512
w = range(-Wdom, Wdom, length=N+1)[1:N] |> collect
dw = w[2] - w[1]
println("w grid: N=$N, dw=$dw, half-length=$Wdom")

args_lin = ModelingArgs((c0=c0,k=k,ω=ω,β2=β2,Ω_g=Ω_g,w0=0.0,Tspan=(-L,L),Δβ=Δβ,γ=γ,ψ0=0.0,θ=π/8),
                        construct_dependent_args_for_vector)
args_circ = ModelingArgs((c0=c0,k=k,ω=ω,β2=β2,Ω_g=Ω_g,w0=0.0,Tspan=(-L,L),Δβ=Δβ,γ=γ,ψ0=π/2,θ=0.0),
                         construct_dependent_args_for_vector)
η = args_lin.eta
a2 = -im*β2*c0^2/2
a0 = im*β2*c0^2*η^2/2
println("η = $η, a2 = $a2, a0 = $a0")

Ylin = args_lin.A .* sech.(η .* w); Qlin = args_lin.B .* sech.(η .* w)
Ycirc = args_circ.A .* sech.(η .* w); Qcirc = args_circ.B .* sech.(η .* w)

M_lin = build_operator(w, Ylin, Qlin, args_lin.ψ0, a2, a0, γ)
vals_lin = report("linear-polarized vector soliton (θ=π/8, ψ0=0)", M_lin, γ)
save_spectrum("vector_linear", vals_lin)

M_circ = build_operator(w, Ycirc, Qcirc, args_circ.ψ0, a2, a0, γ)
vals_circ = report("circular-polarized vector soliton (ψ0=π/2)", M_circ, γ)
save_spectrum("vector_circular", vals_circ)

# ---- scalar bright soliton against v perturbations -------------------------
# bright_reference parameters (Fig. 11 of the draft): narrow pulse, so use a
# smaller window where the tails are zero.
c0b = 1.4; kb = 13.0; ωb = 5.0; β2b = 0.025; Ω_gb = 10.0; Δβb = 25.0; γb = -0.014
Lb = 1.0
Wb = c0b * Lb
Nb = 512
wb = range(-Wb, Wb, length=Nb+1)[1:Nb] |> collect
args_b = ModelingArgs((c0=c0b,k=kb,ω=ωb,β2=β2b,Ω_g=Ω_gb,w0=0.0,Tspan=(-Lb,Lb),Δβ=Δβb,γ=γb),
                      construct_dependent_args_for_bright)
println("scalar: η = $(args_b.eta), A = $(args_b.A)")
a2b = -im*β2b*c0b^2/2
a0b = im*β2b*c0b^2*args_b.eta^2/2
Yb = args_b.A .* sech.(args_b.eta .* wb)
Mb = build_scalar_v_operator(wb, Yb, a2b, a0b, γb)
vals_b = report("scalar bright soliton, v-perturbation sector", Mb, γb)
save_spectrum("scalar_v_sector", vals_b)
println("Done.")
