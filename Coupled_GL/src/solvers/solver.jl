using FFTW
using LinearAlgebra: Tridiagonal, lu, ldiv!, mul!
using ProgressMeter

# method = :fourier            spectral in T, periodic window: T = Tmin + k·ΔT, k = 0..N_T-1
# method = :finite_difference  second-order central differences on the inclusive grid, both ends are nodes
#   bc = :dirichlet  (1st kind) u = v = 0 at both ends
#   bc = :neumann    (2nd kind) ∂T u = ∂T v = 0 at both ends (mirror ghost nodes)
# Splitting in both methods: Strang, L(Δz/2) N(Δz) L(Δz/2), nonlinear step by RK4.
# Fourier applies L exactly in frequency space. Finite differences apply L with Crank–Nicolson.

const SOLVER_BOUNDARIES = Dict(
    :fourier => (:periodic,),
    :finite_difference => (:dirichlet, :neumann),
)

function check_solver_settings(method, bc, N_T, store_every)
    haskey(SOLVER_BOUNDARIES, method) ||
        throw(ArgumentError("method must be :fourier or :finite_difference, got :$method"))
    bc in SOLVER_BOUNDARIES[method] ||
        throw(ArgumentError("method :$method supports bc $(SOLVER_BOUNDARIES[method]), got :$bc"))
    N_T_min = method === :fourier ? 2 : 3
    N_T >= N_T_min ||
        throw(ArgumentError("N_T is too small for method :$method, got $N_T"))
    store_every >= 1 || throw(ArgumentError("store_every must be at least 1, got $store_every"))
    return nothing
end

function solver_time_step(Tspan, N_T, bc)
    if bc === :periodic
        (Tspan[2] - Tspan[1]) / N_T
    else
        (Tspan[2] - Tspan[1]) / (N_T - 1)
    end
end

function solver_time_grid(Tspan, N_T, bc)
    if bc === :periodic
        dT = solver_time_step(Tspan, N_T, bc)
        collect(range(Tspan[1], step=dT, length=N_T))
    else
        collect(range(Tspan[1], Tspan[2], length=N_T))
    end
end

function solve_coupled_gl(
    zspan::Tuple{Real,Real},     # (zmin, zmax)
    Tspan::Tuple{Real,Real},     # (Tmin, Tmax)
    dz::Real,                    # step size in z
    N_T::Int,                    # number of T nodes
    u0::Function,                # u(0,T)
    v0::Function,                # v(0,T)
    Δβ::Real, δ::Real, β2::Real, # dispersion / birefringence
    g::Real, Ω_g::Real,          # gain parameters
    γ::Real;                     # nonlinear coefficient
    method::Symbol = :fourier,   # :fourier or :finite_difference
    bc::Symbol = :periodic,      # :periodic (fourier), :dirichlet or :neumann (finite_difference)
    show_progress = true,
    store = true,                # false: do not keep the full (N_T, N_z) fields
    store_every::Int = 1,        # keep every store_every-th z plane (returned z is subsampled to match)
    on_step = nothing,           # called as on_step(k, z[k], u, v) after every z step
    Δβ_v::Real = Δβ              # birefringence coefficient of the v component (Δβ_v = -Δβ gives the standard opposite-sign case)
)
    check_solver_settings(method, bc, N_T, store_every)

    T  = solver_time_grid(Tspan, N_T, bc)
    h  = solver_time_step(Tspan, N_T, bc)

    N_z = round(Int, (zspan[2] - zspan[1]) / dz) + 1
    z   = range(zspan[1], zspan[2], length=N_z)
    Δz  = step(z)
    stored = 1:store_every:N_z
    z_out = z[stored]

    u = ComplexF64.(u0.(T))
    v = ComplexF64.(v0.(T))
    if bc === :dirichlet
        u[1] = u[end] = 0
        v[1] = v[end] = 0
    end

    linear_half_step! = make_linear_half_step(method, bc, N_T, h, u, v, Δz, Δβ, Δβ_v, δ, β2, g, Ω_g)

    U_out = store ? zeros(ComplexF64, N_T, length(stored)) : nothing
    V_out = store ? zeros(ComplexF64, N_T, length(stored)) : nothing
    if store
        U_out[:,1] .= u
        V_out[:,1] .= v
    end
    isnothing(on_step) || on_step(1, z[1], u, v)

    ws = (; f1u=similar(u), f2u=similar(u), f3u=similar(u), f4u=similar(u),
            f1v=similar(v), f2v=similar(v), f3v=similar(v), f4v=similar(v),
            utmp=similar(u), vtmp=similar(v))

    iter = 2:N_z
    p = show_progress ? Progress(length(iter); desc="Propagating") : nothing

    for k in iter
        linear_half_step!(u, 1)
        linear_half_step!(v, 2)

        rk4_nonlinear!(u, v, Δz, γ, ws)

        linear_half_step!(u, 1)
        linear_half_step!(v, 2)

        if store && (k - 1) % store_every == 0
            idx = (k - 1) ÷ store_every + 1
            U_out[:,idx] .= u
            V_out[:,idx] .= v
        end
        isnothing(on_step) || on_step(k, z[k], u, v)

        show_progress && next!(p)
    end

    return T, z_out, U_out, V_out
end

function make_linear_half_step(method, bc, N_T, h, u, v, Δz, Δβ, Δβ_v, δ, β2, g, Ω_g)
    if method === :fourier
        fourier_half_step(N_T, h, u, v, Δz, Δβ, Δβ_v, δ, β2, g, Ω_g)
    else
        fd_half_step(N_T, h, Δz, Δβ, Δβ_v, δ, β2, g, Ω_g, bc)
    end
end

function fourier_half_step(N_T, h, u, v, Δz, Δβ, Δβ_v, δ, β2, g, Ω_g)
    ω = 2π .* fftfreq(N_T, 1 / h)
    D̃(ω_, Δβ_) = g/2 - g*ω_^2/(2*Ω_g^2) + 1im*(Δβ_/2 - δ*ω_ + β2/2*ω_^2)
    Lin_half = (exp.(D̃.(ω, Δβ) .* Δz/2), exp.(D̃.(ω, Δβ_v) .* Δz/2))
    plans = ((plan_fft!(u), plan_ifft!(u)), (plan_fft!(v), plan_ifft!(v)))
    return function (w, i)
        P, Pinv = plans[i]
        mul!(w, P, w)
        w .*= Lin_half[i]
        mul!(w, Pinv, w)
    end
end

function fd_half_step(N_T, h, Δz, Δβ, Δβ_v, δ, β2, g, Ω_g, bc)
    τ = Δz / 4
    buf = Vector{ComplexF64}(undef, N_T)
    factors = map((Δβ_) -> begin
        lower, diag, upper = fd_linear_bands(N_T, h, Δβ_, δ, β2, g, Ω_g, bc)
        A_minus = Tridiagonal(-τ .* lower, 1 .- τ .* diag, -τ .* upper)
        A_plus  = Tridiagonal( τ .* lower, 1 .+ τ .* diag,  τ .* upper)
        (A_plus, lu(A_minus))
    end, (Δβ, Δβ_v))
    return function (w, i)
        A_plus, F_lin = factors[i]
        mul!(buf, A_plus, w)
        ldiv!(w, F_lin, buf)
    end
end

function fd_linear_bands(N, h, Δβ, δ, β2, g, Ω_g, bc)
    c  = g/2 + 1im*Δβ/2
    a1 = -δ
    a2 = g/(2*Ω_g^2) - 1im*β2/2

    lower = fill(-a1/(2h) + a2/h^2, N-1)
    diag  = fill(c - 2*a2/h^2, N)
    upper = fill( a1/(2h) + a2/h^2, N-1)

    if bc === :dirichlet
        diag[1] = diag[end] = 0
        upper[1] = 0
        lower[end] = 0
    else
        upper[1] = 2*a2/h^2
        lower[end] = 2*a2/h^2
    end
    return ComplexF64.(lower), ComplexF64.(diag), ComplexF64.(upper)
end

function nonlinear_rhs!(du, dv, u, v, γ)
    @. du = 1im*γ * (
        (abs2(u) + (2/3)*abs2(v)) * u +
        (1/3) * v^2 * conj(u)
    )
    @. dv = 1im*γ * (
        (abs2(v) + (2/3)*abs2(u)) * v +
        (1/3) * u^2 * conj(v)
    )
end

function rk4_nonlinear!(u, v, Δz, γ, ws)
    (; f1u, f2u, f3u, f4u, f1v, f2v, f3v, f4v, utmp, vtmp) = ws
    nonlinear_rhs!(f1u, f1v, u, v, γ)
    @. utmp = u + 0.5*Δz*f1u
    @. vtmp = v + 0.5*Δz*f1v
    nonlinear_rhs!(f2u, f2v, utmp, vtmp, γ)
    @. utmp = u + 0.5*Δz*f2u
    @. vtmp = v + 0.5*Δz*f2v
    nonlinear_rhs!(f3u, f3v, utmp, vtmp, γ)
    @. utmp = u + Δz*f3u
    @. vtmp = v + Δz*f3v
    nonlinear_rhs!(f4u, f4v, utmp, vtmp, γ)
    @. u += (Δz/6) * (f1u + 2*f2u + 2*f3u + f4u)
    @. v += (Δz/6) * (f1v + 2*f2v + 2*f3v + f4v)
end
