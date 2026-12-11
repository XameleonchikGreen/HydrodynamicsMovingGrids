using CairoMakie
using LaTeXStrings
using CSV
using DataFrames
using Polynomials

include(joinpath(@__DIR__, "..", "GasDynamics.jl"))
using .GasDynamics

include("setup_tests.jl")
include("figures.jl")
include("cases.jl")
include("plotting.jl")
include("plotting_err.jl")

function run_plot(
    method::NumericalMethod,
    ::Type{T},
    n_cells::Int,
    test_case::Union{Int,Symbol},
    mesh_velocity_alg::Symbol,
    birth_nodes::Bool,
    kill_nodes::Bool,
    take_snapshots::Bool,
    snapshot_step::BigFloat=BigFloat("2e-3"),
    norm::Union{Nothing,GasDynamics.ErrorNorm}=nothing,
) where T <: GridType
    simulate_and_plot(
        T, test_case, n_cells, method, mesh_velocity_alg,
        outdir_for(test_case, mesh_velocity_alg),
        birth_nodes, kill_nodes, norm,
        take_snapshots ? snapshot_step : nothing)
    return nothing
end

function run_err(
    ns_cells::Vector{Int},
    test_case::Int,
    mesh_velocity_alg::Symbol,
    norm::GasDynamics.ErrorNorm=GasDynamics.L1,
)
    simulate_err(test_case, ns_cells, mesh_velocity_alg, ERR_VARIANTS, norm,
                 outdir_for(test_case, mesh_velocity_alg))
    return nothing
end
