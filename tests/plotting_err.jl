const ERR_FIELDS = (:ρ, :u, :p, :energy)
const ERR_COLS   = (:rho, :u, :p, :E)
const ERR_LABELS = (L"\rho_{err}", L"u_{err}", L"p_{err}", L"E_{err}")

const ERR_VARIANTS = (
    (
        key=:st, grid=Static, method=GodunovScheme,
        birth=false, kill = false,
        label="Равномерная сетка",
        c=C_BLUE, marker=:circle, tag=:Ns
    ),
    (
        key=:mv, grid=Moving, method=GodunovScheme,
        birth=false, kill = false,
        label="Адаптивная сетка",
        c=C_ORANGE, marker=:diamond, tag=nothing
    ),
    (
        key=:bn, grid=Moving, method=GodunovScheme,
        birth=true, kill = false,
        label="Сетка с рождением",
        c=C_GREEN, marker=:utriangle, tag=:final_N
    ),
    (
        key=:bk, grid=Moving, method=GodunovScheme,
        birth=true, kill = true,
        label="Сетка с рождением и убийством",
        c=C_LIGHT_BLUE, marker=:dtriangle, tag=:final_N
    ),
    (
        key=:mc, grid=Static, method=MUSCLScheme, 
        birth=false, kill = false,
        label="MUSCL-Hancock",
        c=C_PINK, marker=:rect, tag=nothing
    ),
)

function calculate_degree(acc, h)
    lh = log10.(h)
    return Tuple(
        string(round(Float64(fit(lh, log10.(getfield.(acc, f)), 1)[1]), digits=4))
        for f in ERR_FIELDS
    )
end

function run_variant(v, case_id, N, mesh_velocity_alg, norm)
    grid, _, result, _, _ = run_case(v.grid, case_id, N, v.method(), mesh_velocity_alg,
                                     v.birth, v.kill, norm)
    return result.error, length(grid.nodes) - 1
end

function err_series(case_id, Ns, mesh_velocity_alg, variants=ERR_VARIANTS,
                    norm::GasDynamics.ErrorNorm=GasDynamics.L1)
    results = [run_variant(v, case_id, N, mesh_velocity_alg, norm)
               for N in Ns, v in variants]
    accs = NamedTuple(v.key => [results[j, i][1] for j in eachindex(Ns)]
                      for (i, v) in enumerate(variants))
    final_Ns = NamedTuple(v.key => Int[results[j, i][2] for j in eachindex(Ns)]
                          for (i, v) in enumerate(variants))
    return accs, final_Ns
end

function plot_errs(accs, Ns, final_Ns, variants=ERR_VARIANTS)
    h = 2 ./ Ns
    h_float = Float64.(h)

    panels = map(eachindex(ERR_FIELDS)) do k
        f = ERR_FIELDS[k]
        p = plot(; ERR_STYLE..., ylabel=ERR_LABELS[k])
        for v in variants
            y = [getfield(a, f) for a in accs[v.key]]
            plot!(p, h_float, Float64.(y); ERR_SERIES..., c=v.c, marker=v.marker)
            tags = v.tag === :Ns ? Ns : v.tag === :final_N ? final_Ns[v.key] : nothing
            tags === nothing || annotate!(p, h .* 0.9, y .* 1.15,
                                          text.(string.(tags), 10, v.c, :left))
        end
        x_min, x_max = xlims(p)
        y_min, y_max = ylims(p)
        plot!(p; grid=true, minorgrid=true,
              xlims=(x_min * 0.9, x_max * 1.2), ylims=(y_min * 0.95, y_max * 1.2))
        p
    end

    legend_style = merge(ERR_STYLE, (
        grid=false, showaxis=false, framestyle=:none, legend=:bottom,
        ticks=nothing, xticks=nothing, yticks=nothing,
        xlims=(1, 2), ylims=(1, 2), foreground_color_legend=RGBA(0, 0, 0, 0),
    ))
    legend_plot = plot(; legend_style..., size=(800, 80))
    for v in variants
        plot!(legend_plot, [0], [0]; ERR_SERIES..., label=v.label, c=v.c, marker=v.marker)
    end

    layout = @layout [a b; c d; e{0.15h}]
    return plot(panels..., legend_plot; layout=layout, size=(800, 700), dpi=DPI)
end

function save_errs(accs, Ns, final_Ns, path, variants=ERR_VARIANTS)
    tagged = [v for v in variants if v.tag === :final_N]
    df = DataFrame(Ns=Ns)
    # Совместимость со старым форматом: final_N — первый измельчающийся вариант.
    isempty(tagged) || (df[!, :final_N] = final_Ns[first(tagged).key])
    for v in tagged
        df[!, Symbol("final_N_", v.key)] = final_Ns[v.key]
    end
    for v in variants, (k, f) in enumerate(ERR_FIELDS)
        df[!, Symbol(ERR_COLS[k], "_", v.key)] = [getfield(a, f) for a in accs[v.key]]
    end
    CSV.write(joinpath(path, "plot_errs.csv"), df)
end

function save_degrees(accs, h, path, variants=ERR_VARIANTS)
    open(path * ".txt", "w") do file
        for v in variants
            println(file, join(calculate_degree(accs[v.key], h), ","))
        end
    end
end

function print_errs(accs, Ns, variants)
    for v in variants, (j, N) in enumerate(Ns)
        err = accs[v.key][j]
        println("$(v.label), N=$(N): $(error_sum(err))")
    end
    return nothing
end

function simulate_err(
    case_id::Int,
    Ns::Vector{Int},
    mesh_velocity_alg::Symbol,
    variants=ERR_VARIANTS,
    norm::GasDynamics.ErrorNorm=GasDynamics.L1,
    outdir::Union{Nothing,AbstractString}=nothing,
)
    accs, final_Ns = err_series(case_id, Ns, mesh_velocity_alg, variants, norm)

    if outdir === nothing
        print_errs(accs, Ns, variants)
        return accs
    end

    p = plot_errs(accs, Ns, final_Ns, variants)
    path = save_figure(p, "Approx_degrees_N" * join(Ns, "_"), outdir)
    save_errs(accs, Ns, final_Ns, outdir, variants)
    display(p)
    save_degrees(accs, 2 ./ Ns, path, variants)
    return accs
end
