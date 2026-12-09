const FIELD_LABELS = (L"\rho", L"u", L"p", L"\varepsilon")
const ψ_TOL = BigFloat("1e-5")

function plot_field(x_ex, y_ex, x, y_n, ψ_scaled, label)
    p = plot(x_ex, Float64.(y_ex); FIELD_STYLE..., ylabel=label)
    if ψ_scaled !== nothing
        lo = min(minimum(y_ex), minimum(y_n))
        hi = max(maximum(y_ex), maximum(y_n))
        plot!(p, x, Float64.(ψ_scaled .* (hi - lo) .+ lo);
              FIELD_SERIES..., c=C_BLUE, linestyle=:dash, linewidth=1)
    end
    scatter!(p, x, Float64.(y_n); FIELD_SERIES..., c=C_BLACK)
    return p
end

function plot_solution_fields(cells_ex, cells, exact, numerical, ψ)
    x_ex = Float64.(cells_ex)
    x = Float64.(cells)
    ψ_min, ψ_max = extrema(ψ)
    ψ_scaled = ψ_max - ψ_min > ψ_TOL ? (ψ .- ψ_min) ./ (ψ_max - ψ_min) : nothing
    panels = [plot_field(x_ex, y_ex, x, y_n, ψ_scaled, label)
              for (y_ex, y_n, label) in zip(exact, numerical, FIELD_LABELS)]
    return plot(panels...; layout=(2, 2), size=(800, 450), dpi=DPI)
end

function save_quants(cells_ex, cells, exact, numerical, ψ, path)
    ρ_ex, u_ex, p_ex, E_ex = exact
    ρ_n, u_n, p_n, E_n = numerical
    
    df_n = DataFrame(
        x = Float64.(cells),
        rho = ρ_n, u = u_n, p = p_n, E = E_n,
        psi = ψ
    )
    CSV.write(path * ".csv", df_n)

    df_ex = DataFrame(
        x = Float64.(cells_ex),
        rho = ρ_ex, u = u_ex, p = p_ex, E = E_ex
    )
    CSV.write(path * "_exact.csv", df_ex)
end

function collect_trajectories(snapshots, max_id)
    t = [Float64(s.t) for s in snapshots]
    xs = [Vector{Union{Missing,Float64}}(missing, length(t)) for _ in 1:max_id]
    for (k, s) in enumerate(snapshots), (id, node) in zip(s.ids, s.nodes)
        1 ≤ id ≤ max_id && (xs[id][k] = Float64(node))
    end
    return t, xs
end

function plot_snapshots(snapshots, max_id, N)
    t, xs = collect_trajectories(snapshots, max_id)
    p = plot(; FIELD_STYLE..., ylabel=L"t", margin=5Plots.mm, size=(900, 500))
    for id in 1:max_id
        all(ismissing, xs[id]) && continue
        plot!(p, coalesce.(xs[id], NaN), t;
              FIELD_SERIES..., c = id ≤ N + 1 ? C_BLUE : C_ORANGE)
    end
    return p
end

function save_trajectories(snapshots, max_id, N, path)
    t, xs = collect_trajectories(snapshots, max_id)
    for (suffix, ids) in (("_traj_old.csv", 1:N+1), ("_traj_new.csv", N+2:max_id))
        df = DataFrame(t=t)
        for id in ids
            df[!, Symbol(id)] = xs[id]
        end
        CSV.write(path * suffix, df)
    end
    return nothing
end

function simulate_and_plot(
    ::Type{T},
    case_id::Union{Int,Symbol},
    N::Integer,
    method::GasDynamics.NumericalMethod,
    mesh_velocity_alg::Symbol,
    outdir::AbstractString,
    birth_nodes::Bool=false,
    kill_nodes::Bool=false,
    norm::Union{Nothing,GasDynamics.ErrorNorm}=nothing,
    snapshot_step::Union{Nothing,BigFloat}=nothing,
) where T <: GridType
    grid, config, result, cells_ex, exact = run_case(
        T, case_id, N, method, mesh_velocity_alg,
        birth_nodes, kill_nodes, norm, snapshot_step)
    norm === nothing || print_error(result.error)

    cells = cell_centers(grid)
    numerical = solution_arrays(result.solution, config.physics.γ)
    ψ = 1 ./ result.solution.grid.ψs
    p = plot_solution_fields(cells_ex, cells, exact, numerical, ψ)

    mname = GasDynamics.method_name(method)
    path = save_figure(p, run_label(mname, N, T, birth_nodes, kill_nodes), outdir)
    save_quants(cells_ex, cells, exact, numerical, ψ, path)
    display(p)

    # Если снапшоты собирались, рисуем их отдельно.
    snaps = result.snapshots
    if snapshot_step !== nothing && snaps !== nothing && !isempty(snaps)
        p_traj = plot_snapshots(snaps, grid.max_id, N)
        save_figure(
            p_traj,
            run_label(mname * "_Trajectories", N, T, birth_nodes, kill_nodes),
            outdir
        )
        save_trajectories(snaps, grid.max_id, N, path)
        display(p_traj)
    end
    return nothing
end
