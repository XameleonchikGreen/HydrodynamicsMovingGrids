const REFERENCE_DIR = joinpath(@__DIR__, "..", "..", "CFD_Julia")

function shu_osher(::Type{T}, N, mesh_velocity_alg) where T <: GridType
    grid = Grid(T, N, BigFloat("-5"), BigFloat("5"))
    Wₗ = PrimVars(BigFloat(27 // 7), 4 * sqrt(BigFloat(35)) / 9, BigFloat(31 // 3))

    IC(x::BigFloat) = x ≤ BigFloat("-4") ? Wₗ : 
        PrimVars(BigFloat("1") + BigFloat("0.2") * sin(5x), BigFloat("0"), BigFloat("1"))
    

    Wᵣ = IC(BigFloat("5"))

    BCₗ(_, _) = Wₗ
    BCᵣ(_, _) = Wᵣ

    return make_config(BCₗ, BCᵣ, IC, BigFloat("1.8"), grid, mesh_velocity_alg), grid
end

function woodward_collela(::Type{T}, N, mesh_velocity_alg) where T <: GridType
    grid = Grid(T, N, BigFloat("0"), BigFloat("1"))

    ρ = BigFloat(1)
    u = BigFloat(0)
    IC(x::BigFloat) = x ≤ BigFloat("0.1") ? PrimVars(ρ, u, BigFloat(1000)) : 
                      x ≤ BigFloat("0.9") ? PrimVars(ρ, u, BigFloat("1e-2")) :
                                            PrimVars(ρ, u, BigFloat(100))
    

    BCₗ(_, Ws::Vector{PrimVars}) = mirror(Ws[2])
    BCᵣ(_, Ws::Vector{PrimVars}) = mirror(Ws[end-1])

    return make_config(BCₗ, BCᵣ, IC, BigFloat("0.038"), grid, mesh_velocity_alg), grid
end

const TEST_CASES = Dict{Symbol,Function}(
    :shu_osher        => shu_osher,
    :woodward_collela => woodward_collela,
)

function setup_case(case_id::Symbol, ::Type{T}, N, mesh_velocity_alg) where T <: GridType
    build = get(TEST_CASES, case_id) do
        throw(ArgumentError("неизвестный тест $case_id"))
    end
    return build(T, N, mesh_velocity_alg)
end

function read_reference(dir, file, names)
    df = CSV.read(joinpath(dir, file), DataFrame;
                  delim=' ', header=false, ignorerepeated=true)
    rename!(df, names)
    return df
end

function reference_solution(case_id::Symbol, γ)
    dir = joinpath(REFERENCE_DIR, "09_Euler_1D_Roe_$(case_id)")
    d = read_reference(dir, "solution_d.txt", [:x, :rho_0, :rho])
    v = read_reference(dir, "solution_v.txt", [:x, :rho_u_0, :rho_u])
    e = read_reference(dir, "solution_e.txt", [:x, :e_0, :e])

    ρ = d.rho
    u = v.rho_u ./ ρ
    E = (e.e .- v.rho_u .* u ./ 2) ./ ρ
    p = E .* ρ .* (γ - 1)
    return d.x, (ρ, u, p, E)
end

function prepare_case(case_id::Int, ::Type{T}, N::Integer, alg::Symbol) where T <: GridType
    row = test_row(load_tests(TESTS_CSV), case_id)
    BCₗ, BCᵣ, IC, Wₗ, Wᵣ, t_max = make_problem(row)
    grid = default_grid(T, N)
    config = make_config(BCₗ, BCᵣ, IC, t_max, grid, alg)
    cells_ex = collect(range(X_L, X_R, length=2N + 1))
    exact = exact_solution_arrays(Wₗ, Wᵣ, config, cells_ex)
    exact_op = W⁺(Wₗ, Wᵣ, config.physics.γ, config.physics.ε_newton)
    return grid, config, cells_ex, exact, exact_op
end

function prepare_case(case_id::Symbol, ::Type{T}, N::Integer, alg::Symbol) where T <: GridType
    config, grid = setup_case(case_id, T, N, alg)
    cells_ex, exact = reference_solution(case_id, config.physics.γ)
    return grid, config, cells_ex, exact, nothing
end

function run_case(
    ::Type{T},
    case_id,
    N::Integer,
    method::GasDynamics.NumericalMethod,
    mesh_velocity_alg::Symbol,
    birth_nodes::Bool=false,
    kill_nodes::Bool=false,
    norm::Union{Nothing,GasDynamics.ErrorNorm}=nothing,
    snapshot_step::Union{Nothing,BigFloat}=nothing,
) where T <: GridType
    grid, config, cells_ex, exact, exact_op = prepare_case(case_id, T, N, mesh_velocity_alg)

    if norm !== nothing && exact_op === nothing
        throw(ArgumentError("для теста $case_id нет оператора точного решения — ошибки недоступны"))
    end

    @time result = GasDynamics.simulate(grid, config, method;
        birth_nodes    = birth_nodes,
        kill_nodes     = kill_nodes,
        exact_solution = norm === nothing ? nothing : exact_op,
        error_norm     = norm,
        snapshot_step  = snapshot_step)

    return grid, config, result, cells_ex, exact
end

error_sum(err) = Float64(round(err.ρ + err.p + err.u, digits=8))
print_error(err) = println("Final error: $(error_sum(err))")
