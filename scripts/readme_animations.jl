#!/usr/bin/env julia
# Generate dark- and light-mode README animations for EulerLagrange.jl:
# symbolically derived double-pendulum Hamilton's equations integrated with
# symplectic Gauss(2) versus classical explicit RK4.
#
# Usage:
#   julia --project=docs scripts/readme_animations.jl --results-dir results
#   julia --project=docs scripts/readme_animations.jl --results-dir results --keyframes-only

using CairoMakie
using EulerLagrange
using GeometricIntegrators

function find_img2webp()
    path = Sys.which("img2webp")
    path !== nothing && return path
    fallback = "/opt/homebrew/bin/img2webp"
    isfile(fallback) && return fallback
    error("img2webp not found on PATH (or at $fallback); install webp or pass --keyframes-only.")
end

struct ThemeSpec
    name::String
    bg::String
    panel::String
    border::String
    grid::String
    text::String
    subtext::String
    geo::String
    std::String
end

const DARK_THEME = ThemeSpec(
    "dark",
    "#0D1117",
    "#131922",
    "#2A3546",
    "#1E293B",
    "#E6EDF3",
    "#94A2B6",
    "#38BDF8",
    "#FB923C"
)

const LIGHT_THEME = ThemeSpec(
    "light",
    "#FFFFFF",
    "#F8FAFC",
    "#D8E0E9",
    "#E5EBF2",
    "#0F172A",
    "#54647B",
    "#0284C7",
    "#EA580C"
)

function parse_args(args)
    results_dir = nothing
    keyframes_only = false
    i = 1
    while i <= length(args)
        if args[i] == "--results-dir"
            i < length(args) || error("--results-dir requires a value.")
            results_dir = String(args[i + 1])
            i += 2
        elseif startswith(args[i], "--results-dir=")
            results_dir = String(split(args[i], "="; limit = 2)[2])
            i += 1
        elseif args[i] == "--keyframes-only"
            keyframes_only = true
            i += 1
        else
            error("Unknown argument: $(args[i])")
        end
    end
    (results_dir === nothing || isempty(results_dir)) &&
        error("Pass --results-dir <dir> to specify a non-empty output directory.")
    return (; results_dir, keyframes_only)
end

function style_axis!(ax, th::ThemeSpec)
    ax.backgroundcolor = th.panel
    ax.xgridcolor = th.grid
    ax.ygridcolor = th.grid
    ax.xgridwidth = 0.8
    ax.ygridwidth = 0.8
    ax.topspinecolor = th.border
    ax.bottomspinecolor = th.border
    ax.leftspinecolor = th.border
    ax.rightspinecolor = th.border
    ax.topspinevisible = true
    ax.rightspinevisible = true
    ax.xtickcolor = th.border
    ax.ytickcolor = th.border
    ax.xticklabelcolor = th.subtext
    ax.yticklabelcolor = th.subtext
    ax.xlabelcolor = th.text
    ax.ylabelcolor = th.text
    ax.titlecolor = th.text
    ax.titlesize = 14
    ax.xlabelsize = 12.5
    ax.ylabelsize = 12.5
    ax.xticklabelsize = 11
    ax.yticklabelsize = 11
    return ax
end

function build_header!(
        fig, th::ThemeSpec, title_str, subtitle_str, labels, colors, counter_obs)
    header = fig[1, 1:2] = GridLayout()

    left = header[1, 1] = GridLayout()
    Label(
        left[1, 1], title_str;
        color = th.text, fontsize = 18.5, font = :bold, halign = :left, tellwidth = false
    )
    Label(
        left[2, 1], subtitle_str;
        color = th.subtext, fontsize = 11.5, halign = :left, tellwidth = false
    )
    rowgap!(left, 2)

    right = header[1, 2] = GridLayout()
    leg_entries = [[LineElement(color = c, linewidth = 3.0),
                       MarkerElement(color = c, marker = :circle, markersize = 7)]
                   for c in colors]
    Legend(
        right[1, 1], leg_entries, labels;
        orientation = :horizontal, framevisible = false,
        labelcolor = th.text, labelsize = 12,
        patchsize = (22, 10), colgap = 14, halign = :right, tellwidth = false
    )
    Label(
        right[2, 1], counter_obs;
        color = th.subtext, fontsize = 11.5, halign = :right, tellwidth = false
    )
    rowgap!(right, 2)
    colsize!(header, 1, Relative(0.62))
    colsize!(header, 2, Relative(0.38))
    return header
end

function encode_webp(
        frames::Vector{String}, outpath::String, fps::Int;
        img2webp::String = find_img2webp())
    ms = round(Int, 1000 / fps)
    cmd_args = String["-loop", "0"]
    for (idx, f) in enumerate(frames)
        d = idx == length(frames) ? 1100 : ms
        push!(cmd_args, "-d", string(d), "-mixed", "-q", "82", "-m", "4", f)
    end
    push!(cmd_args, "-o", outpath)
    run(`$img2webp $cmd_args`)
    return outpath
end

function double_pendulum_energy(q, p_mom, par)
    θ₁, θ₂ = q[1], q[2]
    p₁, p₂ = p_mom[1], p_mom[2]
    c = cos(θ₁ - θ₂)
    s = sin(θ₁ - θ₂)
    denom = par.m₂ * par.l₁^2 * par.l₂^2 * (par.m₁ + par.m₂ * s^2)
    T = 0.5 * (
        par.m₂ * par.l₂^2 * p₁^2 +
        (par.m₁ + par.m₂) * par.l₁^2 * p₂^2 -
        2.0 * par.m₂ * par.l₁ * par.l₂ * c * p₁ * p₂
    ) / denom
    V = -(par.m₁ + par.m₂) * par.g * par.l₁ * cos(θ₁) - par.m₂ * par.g * par.l₂ * cos(θ₂)
    return T + V
end

function pendulum_xy(θ₁, θ₂, p)
    x₁ = p.l₁ * sin(θ₁)
    y₁ = -p.l₁ * cos(θ₁)
    x₂ = x₁ + p.l₂ * sin(θ₂)
    y₂ = y₁ - p.l₂ * cos(θ₂)
    return (x₁, y₁, x₂, y₂)
end

function compute_double_pendulum()
    t, q, p = hamiltonian_variables(2)
    params = (m₁ = 1.0, m₂ = 1.0, l₁ = 1.0, l₂ = 1.0, g = 9.81)
    sp = symbolize(params)

    H = double_pendulum_energy(q, p, sp)
    ham_sys = EulerLagrange.HamiltonianSystem(H, t, q, p, sp)
    fns = functions(ham_sys)

    tspan = (0.0, 20.0)
    Δt = 0.025
    q₀ = [2.0, -0.5]
    p₀ = [0.0, 0.0]

    # Symplectic 4th-order Gauss(2) on the compiled HODEProblem
    hprob = HODEProblem(ham_sys, tspan, Δt, q₀, p₀; parameters = params)
    sol_geo = integrate(hprob, Gauss(2))

    # Classical explicit RK4 on the exact same symbolically compiled vector field ż(dz, t, q, p, params)
    function rhs_ham!(dz, t_val, z, par)
        fns.ż(dz, t_val, @view(z[1:2]), @view(z[3:4]), par)
        return dz
    end
    oprob = ODEProblem(rhs_ham!, tspan, Δt, vcat(q₀, p₀); parameters = params)
    sol_rk4 = integrate(oprob, RK4())

    ts = collect(sol_geo.t)
    t_idxs = collect(eachindex(sol_geo.t))

    H0 = double_pendulum_energy(q₀, p₀, params)
    H_scale = abs(H0) + 2.0 * (params.m₁ + params.m₂) * params.g * params.l₁
    err_geo = [max(
                   abs(double_pendulum_energy(sol_geo.q[i], sol_geo.p[i], params) - H0) /
                   H_scale, 1e-16)
               for i in t_idxs]
    err_rk4 = [max(
                   abs(double_pendulum_energy(
                       @view(sol_rk4.q[i][1:2]), @view(sol_rk4.q[i][3:4]), params) - H0) /
                   H_scale,
                   1e-16
               )
               for i in t_idxs]

    xy_geo = [pendulum_xy(sol_geo.q[i][1], sol_geo.q[i][2], params) for i in t_idxs]
    xy_rk4 = [pendulum_xy(sol_rk4.q[i][1], sol_rk4.q[i][2], params) for i in t_idxs]

    return (; ts, params, xy_geo, xy_rk4, err_geo, err_rk4, Δt)
end

function render_double_pendulum(
        data, th::ThemeSpec, outdir::String;
        keyframes_only::Bool, img2webp::String = "")
    n_total = length(data.ts)
    frame_indices = unique(round.(Int, range(1, n_total; length = 200)))
    n_frames = length(frame_indices)
    trail_len = 55

    k_obs = Observable(1)
    counter_obs = @lift("t = $(round(data.ts[frame_indices[$k_obs]]; digits = 1)) s  (Δt = $(data.Δt))")

    fig = Figure(size = (960, 480), backgroundcolor = th.bg, figure_padding = (
        18, 22, 16, 16))
    build_header!(
        fig, th,
        "Symbolically Derived Double Pendulum",
        "EulerLagrange.HamiltonianSystem → HODEProblem • chaotic swing (θ₀ = (2.0, −0.5) rad)",
        ["Gauss(2) symplectic", "RK4 explicit"],
        [th.geo, th.std],
        counter_obs
    )

    body = fig[2, 1:2] = GridLayout()
    colgap!(body, 22)
    rowgap!(fig.layout, 10)

    ax_pend = Axis(
        body[1, 1];
        title = "Double-Pendulum Configuration",
        xlabel = "x",
        ylabel = "y",
        aspect = DataAspect()
    )
    style_axis!(ax_pend, th)
    L_max = data.params.l₁ + data.params.l₂ + 0.28
    xlims!(ax_pend, -L_max, L_max)
    ylims!(ax_pend, -L_max, L_max)

    # Subtle outer reach circle and pivot
    φ = range(0, 2π; length = 180)
    lines!(
        ax_pend,
        (data.params.l₁ + data.params.l₂) .* cos.(φ),
        (data.params.l₁ + data.params.l₂) .* sin.(φ);
        color = (th.subtext, 0.22), linestyle = :dash, linewidth = 1.0
    )

    # RK4 trail & rods (drawn first so symplectic sits crisply on top)
    rk4_trail_pts = @lift begin
        idx = frame_indices[$k_obs]
        i0 = max(1, idx - trail_len)
        Point2f[(data.xy_rk4[j][3], data.xy_rk4[j][4]) for j in i0:idx]
    end
    rk4_trail_cols = @lift begin
        idx = frame_indices[$k_obs]
        i0 = max(1, idx - trail_len)
        m = idx - i0 + 1
        [Makie.to_color((th.std, 0.08 + 0.72 * ((j - 1) / max(m - 1, 1))^1.6)) for j in 1:m]
    end
    lines!(ax_pend, rk4_trail_pts; color = rk4_trail_cols, linewidth = 2.0)

    rk4_rod = @lift begin
        x1, y1, x2, y2 = data.xy_rk4[frame_indices[$k_obs]]
        Point2f[(0.0, 0.0), (x1, y1), (x2, y2)]
    end
    lines!(ax_pend, rk4_rod; color = (th.std, 0.85), linewidth = 2.6)
    scatter!(
        ax_pend,
        @lift(Point2f[
            (data.xy_rk4[frame_indices[$k_obs]][1], data.xy_rk4[frame_indices[$k_obs]][2]),
            (data.xy_rk4[frame_indices[$k_obs]][3], data.xy_rk4[frame_indices[$k_obs]][4])]);
        color = th.std, markersize = [9, 11], strokecolor = th.bg, strokewidth = 1.2
    )

    # Gauss(2) symplectic trail & rods
    geo_trail_pts = @lift begin
        idx = frame_indices[$k_obs]
        i0 = max(1, idx - trail_len)
        Point2f[(data.xy_geo[j][3], data.xy_geo[j][4]) for j in i0:idx]
    end
    geo_trail_cols = @lift begin
        idx = frame_indices[$k_obs]
        i0 = max(1, idx - trail_len)
        m = idx - i0 + 1
        [Makie.to_color((th.geo, 0.08 + 0.85 * ((j - 1) / max(m - 1, 1))^1.6)) for j in 1:m]
    end
    lines!(ax_pend, geo_trail_pts; color = geo_trail_cols, linewidth = 2.4)

    geo_rod = @lift begin
        x1, y1, x2, y2 = data.xy_geo[frame_indices[$k_obs]]
        Point2f[(0.0, 0.0), (x1, y1), (x2, y2)]
    end
    lines!(ax_pend, geo_rod; color = th.geo, linewidth = 3.0)
    scatter!(
        ax_pend,
        @lift(Point2f[
            (data.xy_geo[frame_indices[$k_obs]][1], data.xy_geo[frame_indices[$k_obs]][2]),
            (data.xy_geo[frame_indices[$k_obs]][3], data.xy_geo[frame_indices[$k_obs]][4])]);
        color = th.geo, markersize = [10, 12], strokecolor = th.bg, strokewidth = 1.3
    )
    scatter!(ax_pend, [0.0], [0.0]; color = th.text, markersize = 7)

    # Right panel: Relative energy error |ΔH| / E₀
    ax_err = Axis(
        body[1, 2];
        title = "Normalized Energy Error  |H(t) − H₀| / E₀",
        xlabel = "Time t (s)",
        ylabel = "|ΔH(t)| / E₀",
        yscale = log10
    )
    style_axis!(ax_err, th)
    xlims!(ax_err, 0.0, data.ts[end])
    ymin = 10.0^floor(log10(min(minimum(@view(data.err_geo[2:end])), 1e-8)))
    ymax = 10.0^ceil(log10(max(maximum(data.err_rk4), 1e-1)) + 0.4)
    ylims!(ax_err, max(ymin, 1e-12), min(ymax, 10.0))

    lines!(
        ax_err,
        @lift(data.ts[1:frame_indices[$k_obs]]),
        @lift(data.err_rk4[1:frame_indices[$k_obs]]);
        color = th.std, linewidth = 2.2
    )
    lines!(
        ax_err,
        @lift(data.ts[1:frame_indices[$k_obs]]),
        @lift(data.err_geo[1:frame_indices[$k_obs]]);
        color = th.geo, linewidth = 2.4
    )
    scatter!(
        ax_err,
        @lift([data.ts[frame_indices[$k_obs]]]),
        @lift([data.err_rk4[frame_indices[$k_obs]]]);
        color = th.std, markersize = 8, strokecolor = th.bg, strokewidth = 1.2
    )
    scatter!(
        ax_err,
        @lift([data.ts[frame_indices[$k_obs]]]),
        @lift([data.err_geo[frame_indices[$k_obs]]]);
        color = th.geo, markersize = 8, strokecolor = th.bg, strokewidth = 1.2
    )

    colsize!(body, 1, Relative(0.49))
    colsize!(body, 2, Relative(0.51))

    mkpath(outdir)
    if keyframes_only
        k_obs[] = n_frames
        out = joinpath(outdir, "double_pendulum_$(th.name)_keyframe.png")
        save(out, fig; px_per_unit = 1.5)
        return out
    end

    img2webp_bin = isempty(img2webp) ? find_img2webp() : img2webp
    out = joinpath(outdir, "double_pendulum_$(th.name).webp")
    mktempdir() do frame_dir
        frame_paths = String[]
        for k in 1:n_frames
            k_obs[] = k
            fp = joinpath(frame_dir, "frame_$(lpad(k, 4, '0')).png")
            save(fp, fig; px_per_unit = 1.25)
            push!(frame_paths, fp)
        end
        encode_webp(frame_paths, out, 24; img2webp = img2webp_bin)
    end
    return out
end

function main(args = ARGS)
    opts = parse_args(args)
    img2webp = opts.keyframes_only ? "" : find_img2webp()
    data = compute_double_pendulum()
    for th in (DARK_THEME, LIGHT_THEME)
        out = render_double_pendulum(
            data, th, opts.results_dir; keyframes_only = opts.keyframes_only, img2webp)
        println("Wrote ", out, " (", round(filesize(out) / 1024; digits = 1), " KiB)")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
