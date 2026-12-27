using Plots
using GeneralizedSchrodingerResearch.CoupledGL.CoupledGLAnalytical
using GeneralizedSchrodingerResearch.CoupledGL: RESULTS_DIR
using Printf

# Generate the figures for the paper from the saved CSV data and from the
# analytical solution module.  Output: Coupled_GL/results/paper/figures/

const PAPERDIR = joinpath(RESULTS_DIR, "paper")
const FIGDIR   = joinpath(PAPERDIR, "figures")
mkpath(FIGDIR)

# ---------- helpers ---------------------------------------------------------
function loadcsv(fn)
    lines = filter(l -> !isempty(strip(l)), readlines(fn))
    hdr = strip.(split(lines[1], ','))
    data = zeros(Float64, length(lines) - 1, length(hdr))
    for (i, l) in enumerate(lines[2:end])
        parts = split(l, ',')
        for j in 1:length(hdr)
            data[i, j] = parse(Float64, parts[j])
        end
    end
    return hdr, data
end

getcol(hdr, data, name) = data[:, findfirst(==(name), hdr)]

function fit_slope(x, y)
    X = log10.(x); Y = log10.(y)
    A = [ones(length(X)) X]
    return (A \ Y)[2]
end

function save_fig(p, name; w=900, h=600)
    fn = joinpath(FIGDIR, name)
    savefig(p, fn)
    println("saved ", fn)
    return fn
end

# ===========================================================================
# Fig. 1  Exact scalar solutions (tanh, sn, bright)
# ===========================================================================
let
    T = range(-10, 10, length=1200)
    tanh_args = ModelingArgs((c0=1.4, k=13.0, ω=0.0, β2=0.027, Ω_g=66.0, w0=0.0, Tspan=(-10.0,10.0), mu=0.97, I1=0.1),
                             construct_dependent_args_for_tanh)
    sn_args = ModelingArgs((c0=1.4, k=13.0, ω=0.0, β2=0.027, Ω_g=66.0, w0=0.0, Tspan=(-10.0,10.0), Δβ=25.975103786000002, γ=0.014640529845374997),
                           construct_dependent_args_for_sn)
    bright_args = ModelingArgs((c0=1.4, k=13.0, ω=5.0, β2=0.025, Ω_g=10.0, w0=0.0, Tspan=(-10.0,10.0), Δβ=25.0, γ=-0.014),
                               construct_dependent_args_for_bright)
    p1 = plot(T, [abs(tanh_solution(0.0, t, tanh_args)) for t in T]; xlabel="t", ylabel="|u(0,t)|",
              title="(a) tanh (dark)", lw=2, color=:black, legend=false, ylims=(0,1.05))
    p2 = plot(T, [abs(sn_solution(0.0, t, sn_args)) for t in T]; xlabel="t", ylabel="|u(0,t)|",
              title="(b) Jacobi sn", lw=2, color=:darkgreen, legend=false, ylims=(0,1.05))
    Tb = range(-0.5, 0.5, length=1200)
    p3 = plot(Tb, [abs(bright_solution(0.0, t, bright_args)) for t in Tb]; xlabel="t", ylabel="|u(0,t)|",
              title="(c) bright sech", lw=2, color=:darkblue, legend=false)
    p = plot(p1, p2, p3; layout=(1,3), size=(1200, 380), dpi=300, left_margin=5Plots.mm, bottom_margin=5Plots.mm)
    save_fig(p, "sol_scalar.png"; w=1200, h=380)
end

# ===========================================================================
# Fig. 2  Vector solitons: envelopes and polarization ellipses
# ===========================================================================
let
    T = range(-10, 10, length=1200)
    lin = ModelingArgs((c0=1.4,k=13.52,ω=1.5,β2=0.027,Ω_g=66.0,w0=0.0,Tspan=(-10.0,10.0),Δβ=25.0,γ=-0.07,ψ0=0.0,θ=π/8),
                       construct_dependent_args_for_vector)
    circ = ModelingArgs((c0=1.4,k=13.52,ω=1.5,β2=0.027,Ω_g=66.0,w0=0.0,Tspan=(-10.0,10.0),Δβ=25.0,γ=-0.07,ψ0=π/2,θ=0.0),
                        construct_dependent_args_for_vector)
    ulin(T) = abs(vector_u_solution(0.0, T, lin)); vlin(T) = abs(vector_v_solution(0.0, T, lin))
    ucirc(T) = abs(vector_u_solution(0.0, T, circ)); vcirc(T) = abs(vector_v_solution(0.0, T, circ))

    p1 = plot(T, ulin.(T); label="|u|", color=:blue, lw=2, xlabel="t", ylabel="envelope", title="(a) linear, θ=π/8")
    plot!(p1, T, vlin.(T); label="|v|", color=:red, lw=2, ls=:dash)
    p2 = plot(T, ucirc.(T); label="|u|", color=:blue, lw=2, xlabel="t", ylabel="envelope", title="(b) circular, ψ0=π/2")
    plot!(p2, T, vcirc.(T); label="|v|", color=:red, lw=2, ls=:dash)

    # polarization ellipses: (Re u, Re v) over one carrier cycle at the pulse peak
    θc = range(0, 2π, length=400)
    ux_lin = real.(lin.A .* exp.(im .* θc)); vy_lin = real.(lin.B .* exp.(im .* (θc .+ lin.ψ0)))
    ux_circ = real.(circ.A .* exp.(im .* θc)); vy_circ = real.(circ.B .* exp.(im .* (θc .+ circ.ψ0)))
    p3 = plot(ux_lin, vy_lin; aspect_ratio=:equal, xlabel="Re u", ylabel="Re v", title="(c) polarization, linear",
              color=:blue, lw=2, legend=false)
    p4 = plot(ux_circ, vy_circ; aspect_ratio=:equal, xlabel="Re u", ylabel="Re v", title="(d) polarization, circular",
              color=:red, lw=2, legend=false)
    p = plot(p1, p2, p3, p4; layout=(2,2), size=(1000, 760), dpi=300)
    save_fig(p, "sol_vector.png"; w=1000, h=760)
end

# ===========================================================================
# Fig. 3  Convergence / order studies
# ===========================================================================
let
    function panel_conv(files, xcol, ycol, labels, colors, shapes, xlab; fit=true)
        p = plot(xlabel=xlab, ylabel="max relative error, %", legend=:best, dpi=300, xscale=:log10, yscale=:log10)
        for (f, lab, col, sh) in zip(files, labels, colors, shapes)
            hdr, d = loadcsv(joinpath(RESULTS_DIR, "convergence", f))
            x = getcol(hdr, d, xcol); y = getcol(hdr, d, ycol)
            scatter!(p, x, y; label=lab, color=col, marker=sh, markersize=6)
            if fit && length(x) >= 3
                s = fit_slope(x, y)
                xr = range(minimum(x), maximum(x), length=100)
                c = sum(log10.(y) .- s .* log10.(x)) / length(x)
                plot!(p, xr, 10 .^ (c .+ s .* log10.(xr)); label="slope $(round(s, digits=2))", color=col, ls=:dot, lw=1.5)
            end
        end
        p
    end

    pa = panel_conv(["convergence_dz.csv", "convergence_dz_sn.csv"], "dz", "max_relative_error_percent",
                    ["bright", "sn"], [:blue, :darkgreen], [:circle, :square], "Δz"; fit=true)
    title!(pa, "(a) Fourier, Δz")
    pb = panel_conv(["convergence_dt.csv", "convergence_dt_sn.csv"], "dt", "max_relative_error_percent",
                    ["bright", "sn"], [:blue, :darkgreen], [:circle, :square], "Δt"; fit=false)
    title!(pb, "(b) Fourier, Δt")

    # finite-difference exact modes
    pc = plot(xlabel="step", ylabel="max relative error, %", legend=:best, dpi=300, xscale=:log10, yscale=:log10)
    for (f, xcol, lab, col, sh) in [
        ("fd_convergence_mode_dz_dirichlet.csv", "dz", "FD mode Δz", :purple, :utriangle),
        ("fd_convergence_mode_dt_dirichlet.csv", "dT", "FD mode Δt", :orange, :diamond)]
        hdr, d = loadcsv(joinpath(RESULTS_DIR, f))
        x = getcol(hdr, d, xcol); y = getcol(hdr, d, "max_relative_error_percent")
        scatter!(pc, x, y; label=lab, color=col, marker=sh, markersize=6)
        s = fit_slope(x, y)
        xr = range(minimum(x), maximum(x), length=100)
        c = sum(log10.(y) .- s .* log10.(x)) / length(x)
        plot!(pc, xr, 10 .^ (c .+ s .* log10.(xr)); label="slope $(round(s, digits=2))", color=col, ls=:dot, lw=1.5)
    end
    title!(pc, "(c) finite difference")

    pd = panel_conv(["validation_convergence.csv", "validation_convergence_sn.csv"], "h", "max_relative_error_percent",
                    ["bright", "sn"], [:blue, :darkgreen], [:circle, :square], "h  (Δz = h², Δt = h)"; fit=true)
    title!(pd, "(d) combined refinement")

    p = plot(pa, pb, pc, pd; layout=(2,2), size=(1200, 900), dpi=300,
             left_margin=5Plots.mm, bottom_margin=5Plots.mm)
    save_fig(p, "order_studies.png"; w=1200, h=900)
end

# ===========================================================================
# Fig. 4  Energy exchange for the gamma scan
# ===========================================================================
let
    gammas = [0.0, -0.007, -0.014, -0.028]
    panels = []
    for (i, g) in enumerate(gammas)
        hdr, d = loadcsv(joinpath(PAPERDIR, @sprintf("polarization_gamma=%.4f.csv", g)))
        z = getcol(hdr, d, "z"); Eu = getcol(hdr, d, "E_u"); Ev = getcol(hdr, d, "E_v")
        p = plot(z, Eu; label="E_u", color=:blue, lw=2, xlabel="z", ylabel="energy",
                 title="($(('a','b','c','d')[i])) γ = $g")
        plot!(p, z, Ev; label="E_v", color=:red, lw=2)
        push!(panels, p)
    end
    p = plot(panels...; layout=(2,2), size=(1100, 760), dpi=300, bottom_margin=5Plots.mm, left_margin=5Plots.mm)
    save_fig(p, "energy_gamma.png"; w=1100, h=760)
end

# ===========================================================================
# Fig. 5  |u| and |v| fields for the gamma_ref exchange
# ===========================================================================
let
    hdr, d = loadcsv(joinpath(PAPERDIR, "fields_gamma=gamma_ref.csv"))
    z = getcol(hdr, d, "z"); T = getcol(hdr, d, "T")
    uz = unique(round.(z, digits=6)); Tz = unique(round.(T, digits=6))
    nz = length(uz); nT = length(Tz)
    absu = zeros(nT, nz); absv = zeros(nT, nz)
    # rows are ordered z outer, T inner
    for j in 1:nz, i in 1:nT
        r = (j - 1) * nT + i
        absu[i, j] = hypot(d[r, 3], d[r, 4])
        absv[i, j] = hypot(d[r, 5], d[r, 6])
    end
    p1 = heatmap(uz, Tz, absu; xlabel="z", ylabel="t", title="(a) |u(z,t)|", color=:plasma, dpi=300)
    p2 = heatmap(uz, Tz, absv; xlabel="z", ylabel="t", title="(b) |v(z,t)|", color=:plasma, dpi=300)
    p = plot(p1, p2; layout=(1,2), size=(1200, 520), dpi=300, bottom_margin=5Plots.mm, left_margin=5Plots.mm)
    save_fig(p, "fields_exchange.png"; w=1200, h=520)
end

# ===========================================================================
# Fig. 6  Poincare sphere and Stokes components
# ===========================================================================
let
    hdr, d = loadcsv(joinpath(PAPERDIR, "polarization_gamma=-0.0140.csv"))
    z = getcol(hdr, d, "z"); n1 = getcol(hdr, d, "n1"); n2 = getcol(hdr, d, "n2"); n3 = getcol(hdr, d, "n3")
    p1 = plot(z, n1; label="n1", color=:blue, lw=2, xlabel="z", ylabel="normalized Stokes", title="(a) Stokes components")
    plot!(p1, z, n2; label="n2", color=:red, lw=2)
    plot!(p1, z, n3; label="n3", color=:green, lw=2)
    # 3D unit sphere wireframe + trajectory
    th = range(0, π, length=60); ph = range(0, 2π, length=61)
    p2 = plot(sin.(th) .* cos(ph[1]), sin.(th) .* sin(ph[1]), cos.(th);
              color=:lightgray, lw=0.6, label="", xlabel="n1", ylabel="n2", zlabel="n3",
              title="(b) Poincaré sphere", camera=(30, 25), dpi=300, legend=false)
    for φ in ph[1:10:end]
        plot!(p2, sin.(th) .* cos(φ), sin.(th) .* sin(φ), cos.(th); color=:lightgray, lw=0.6, label="")
    end
    for θ in th[1:8:end]
        plot!(p2, sin(θ) .* cos.(ph), sin(θ) .* sin.(ph), fill(cos(θ), length(ph)); color=:lightgray, lw=0.6, label="")
    end
    plot!(p2, n1, n2, n3; color=:blue, lw=2.5, label="")
    scatter!(p2, [n1[1]], [n2[1]], [n3[1]]; color=:red, markersize=5, label="")
    p = plot(p1, p2; layout=(1,2), size=(1200, 520), dpi=300, bottom_margin=5Plots.mm)
    save_fig(p, "poincare.png"; w=1200, h=520)
end

# ===========================================================================
# Fig. 7  Exact global Stokes balance
# ===========================================================================
let
    hdr, d = loadcsv(joinpath(PAPERDIR, "field_diagnostics_gamma=-0.0140.csv"))
    z = getcol(hdr, d, "z"); G1 = getcol(hdr, d, "G1"); G2 = getcol(hdr, d, "G2")
    Q1 = getcol(hdr, d, "Q1"); Q2 = getcol(hdr, d, "Q2")
    γ = -0.014
    dG1 = similar(G1); dG2 = similar(G2)
    dG1 .= NaN; dG2 .= NaN
    for i in 2:length(z)-1
        dG1[i] = (G1[i+1] - G1[i-1]) / (z[i+1] - z[i-1])
        dG2[i] = (G2[i+1] - G2[i-1]) / (z[i+1] - z[i-1])
    end
    ok = .!isnan.(dG1)
    p1 = scatter(dG1[ok], -(2γ/3) .* Q1[ok]; label="dG1/dz", color=:blue, markersize=3, alpha=0.6,
                 xlabel="measured derivative", ylabel="prediction", title="(a) global Stokes balance", dpi=300)
    scatter!(p1, dG2[ok], (2γ/3) .* Q2[ok]; label="dG2/dz", color=:red, markersize=3, alpha=0.6)
    lims = (minimum(vcat(dG1[ok], dG2[ok])) * 1.05, maximum(vcat(dG1[ok], dG2[ok])) * 1.05)
    plot!(p1, [lims[1], lims[2]], [lims[1], lims[2]]; ls=:dash, color=:black, label="y = x")
    err1 = abs.(dG1[ok] .+ (2γ/3) .* Q1[ok]) ./ max.(abs.((2γ/3) .* Q1[ok]), 1e-12)
    err2 = abs.(dG2[ok] .- (2γ/3) .* Q2[ok]) ./ max.(abs.((2γ/3) .* Q2[ok]), 1e-12)
    p2 = plot(z[ok], err1; label="dG1/dz", color=:blue, lw=1.5, yscale=:log10, xlabel="z",
              ylabel="relative error", title="(b) identity residual", dpi=300)
    plot!(p2, z[ok], err2; label="dG2/dz", color=:red, lw=1.5)
    p = plot(p1, p2; layout=(1,2), size=(1200, 520), dpi=300, bottom_margin=5Plots.mm, left_margin=5Plots.mm)
    save_fig(p, "stokes_balance.png"; w=1200, h=520)
end

# ===========================================================================
# Fig. 8  Reduced model vs simulation
# ===========================================================================
let
    hdr, d = loadcsv(joinpath(PAPERDIR, "polarization_gamma=-0.0140.csv"))
    z = getcol(hdr, d, "z"); n1 = getcol(hdr, d, "n1"); n2 = getcol(hdr, d, "n2"); n3 = getcol(hdr, d, "n3")
    Δeff = atan.(n3, n2)
    # unwrap
    for i in 2:length(Δeff)
        while Δeff[i] - Δeff[i-1] > π; Δeff[i] -= 2π; end
        while Δeff[i] - Δeff[i-1] < -π; Δeff[i] += 2π; end
    end
    hdrr, dr = loadcsv(joinpath(PAPERDIR, "reduced_model_gamma=gamma_ref.csv"))
    zr = getcol(hdrr, dr, "z"); ur = getcol(hdrr, dr, "u"); Δr = getcol(hdrr, dr, "Delta")
    p1 = plot(z, n1; label="simulation", color=:blue, lw=2, xlabel="z", ylabel="(E_u-E_v)/(E_u+E_v)",
              title="(a) energy imbalance", dpi=300)
    plot!(p1, zr, ur; label="reduced model", color=:red, ls=:dash, lw=2)
    p2 = plot(z, Δeff; label="simulation", color=:blue, lw=2, xlabel="z", ylabel="relative phase Δ",
              title="(b) relative phase", dpi=300)
    plot!(p2, zr, Δr; label="reduced model", color=:red, ls=:dash, lw=2)
    p = plot(p1, p2; layout=(1,2), size=(1200, 520), dpi=300, bottom_margin=5Plots.mm, left_margin=5Plots.mm)
    save_fig(p, "reduced_model.png"; w=1200, h=520)
end

# ===========================================================================
# Fig. 9  Linear stability spectra and algebraic growth
# ===========================================================================
let
    function spec_panel(file, lab, col, ylim, title_)
        hdr, d = loadcsv(joinpath(PAPERDIR, file))
        re = getcol(hdr, d, "re"); im = getcol(hdr, d, "im")
        ok = abs.(im) .<= ylim
        p = scatter(re[ok], im[ok]; label=lab, color=col, markersize=2, alpha=0.7,
                    xlabel="Re λ", ylabel="Im λ", title=title_, legend=false, dpi=300)
        xlims!(p, -0.002, 0.002)
        return p
    end
    pa = spec_panel("spectrum_scalar_v_sector.csv", "scalar v-sector", :blue, 10.0, "(a) scalar soliton, v-sector")
    hdr, d = loadcsv(joinpath(PAPERDIR, "spectrum_vector_linear.csv"))
    re = getcol(hdr, d, "re"); im = getcol(hdr, d, "im")
    ok = abs.(im) .<= 5.0
    pb = scatter(re[ok], im[ok]; label="linear", color=:orange, markersize=2, alpha=0.7,
                 xlabel="Re λ", ylabel="Im λ", title="(b) vector solitons", legend=:topright, dpi=300)
    hdr, d = loadcsv(joinpath(PAPERDIR, "spectrum_vector_circular.csv"))
    re = getcol(hdr, d, "re"); im = getcol(hdr, d, "im")
    ok = abs.(im) .<= 5.0
    scatter!(pb, re[ok], im[ok]; label="circular", color=:green, markersize=2, alpha=0.7)
    xlims!(pb, -0.002, 0.002)
    # algebraic growth panel
    hdr, d = loadcsv(joinpath(PAPERDIR, "scalar_v_perturbation_eps=0.01.csv"))
    z = getcol(hdr, d, "z"); Ev = getcol(hdr, d, "E_v")
    pc = plot(z, Ev; label="E_v (simulation)", color=:blue, lw=2, xlabel="z", ylabel="E_v",
              title="(c) scalar soliton + 1% v", dpi=300)
    c = sum(Ev .* z.^2) / sum(z.^4)
    plot!(pc, z, c .* z.^2; label="∝ z²", color=:red, ls=:dash, lw=2)
    p = plot(pa, pb, pc; layout=(1,3), size=(1500, 460), dpi=300, bottom_margin=5Plots.mm, left_margin=5Plots.mm)
    save_fig(p, "stability.png"; w=1500, h=460)
end

# ===========================================================================
# Fig. 10  Perturbed circular vector soliton
# ===========================================================================
let
    p1 = plot(xlabel="z", ylabel="n1", title="(a) energy imbalance", dpi=300)
    p2 = plot(xlabel="z", ylabel="n3", title="(b) circular Stokes component", dpi=300)
    for (δ, col) in ((0.05, :blue), (0.2, :red))
        hdr, d = loadcsv(joinpath(PAPERDIR, @sprintf("circular_perturbed_delta=%.2f.csv", δ)))
        z = getcol(hdr, d, "z"); n1 = getcol(hdr, d, "n1"); n3 = getcol(hdr, d, "n3")
        plot!(p1, z, n1; label="δ = $δ", color=col, lw=1.5)
        plot!(p2, z, n3; label="δ = $δ", color=col, lw=1.5)
    end
    ylims!(p2, 0.975, 1.005)
    p = plot(p1, p2; layout=(1,2), size=(1200, 460), dpi=300, bottom_margin=5Plots.mm)
    save_fig(p, "perturbed_circular.png"; w=1200, h=460)
end

# ===========================================================================
# Fig. 11  Birefringence sign
# ===========================================================================
let
    hdrp, dp = loadcsv(joinpath(PAPERDIR, "birefringence_exchange_plus.csv"))
    hdrm, dm = loadcsv(joinpath(PAPERDIR, "birefringence_exchange_minus.csv"))
    zp = getcol(hdrp, dp, "z"); Eup = getcol(hdrp, dp, "E_u")
    zm = getcol(hdrm, dm, "z"); Eum = getcol(hdrm, dm, "E_u")
    p1 = plot(zp, Eup; label="σ = +1 (same sign)", color=:blue, lw=2, xlabel="z", ylabel="E_u", title="(a) energy exchange", dpi=300)
    plot!(p1, zm, Eum; label="σ = −1 (opposite sign)", color=:red, lw=2)
    n2m = getcol(hdrm, dm, "n2"); n3m = getcol(hdrm, dm, "n3")
    p2 = plot(zm, n2m; label="n2", color=:blue, lw=1.2, xlabel="z", ylabel="normalized Stokes",
              title="(b) σ = −1: Stokes components (zoom)", dpi=300)
    plot!(p2, zm, n3m; label="n3", color=:red, lw=1.2)
    xlims!(p2, 0, 4)
    ylims!(p2, -0.25, 0.25)
    annotate!(p1, 25, 45, text("σ = −1: |ΔE_u| < 0.06", 9, :black))
    p = plot(p1, p2; layout=(1,2), size=(1200, 480), dpi=300, bottom_margin=5Plots.mm)
    save_fig(p, "birefringence.png"; w=1200, h=480)
end

println("All figures written to ", FIGDIR)
