const ERR_FIELDS = (:ρ, :u, :p, :energy)
const ERR_COLS   = (:rho, :u, :p, :E)
const ERR_LABELS = (L"\rho_{err}", L"u_{err}", L"p_{err}", L"E_{err}")

const ERR_VARIANTS = (
    (
        key=:st, grid=Static, method=GodunovScheme,
        birth=false, kill = false,
        label="Равномерная сетка",
        c=C_BLUE, marker=:circle, tag=:Ns, tag_dy=1.2
    ),
    (
        key=:mv, grid=Moving, method=GodunovScheme,
        birth=false, kill = false,
        label="Адаптивная сетка",
        c=C_ORANGE, marker=:diamond, tag=nothing, tag_dy=1.2
    ),
    (
        key=:bn, grid=Moving, method=GodunovScheme,
        birth=true, kill = false,
        label="Измельчающаяся сетка",
        c=C_GREEN, marker=:utriangle, tag=:final_N, tag_dy=1.2
    ),
    (
        key=:bk, grid=Moving, method=GodunovScheme,
        birth=true, kill = true,
        label="Измельчающаяся сетка с убийством",
        c=C_LIGHT_BLUE, marker=:dtriangle, tag=:final_N, tag_dy=0.8
    ),
    (
        key=:mc, grid=Static, method=MUSCLScheme, 
        birth=false, kill = false,
        label="MUSCL-Hancock",
        c=C_PINK, marker=:rect, tag=nothing, tag_dy=1.2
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
    h = Float64.(2 ./ Ns)

    return with_theme(ERR_THEME) do
        fig = Figure(size = (1200, 800))

        axs = map(eachindex(ERR_FIELDS)) do k
            f = ERR_FIELDS[k]
            i, j = fldmod1(k, 2)
            ax = Axis(fig[i, j]; xlabel = L"h", ylabel = ERR_LABELS[k])

            for v in variants
                y = Float64.(getfield.(accs[v.key], f))
                scatterlines!(ax, h, y; color = v.c, marker = v.marker, label = v.label)

                tags = v.tag === :Ns ? Ns : v.tag === :final_N ? final_Ns[v.key] : nothing
                tags === nothing || text!(ax, Point2f.(h .* 0.95, y .* v.tag_dy);
                                          text = string.(tags), color = v.c,
                                          align = (:left, :center), space = :data)
            end
            ax
        end

        Legend(fig[3, 1:2], axs[1])
        rowsize!(fig.layout, 3, Fixed(120))
        fig
    end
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
