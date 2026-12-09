const DPI = 600

const C_ORANGE = "#E69F00"
const C_BLACK = "#000000"
const C_BLUE = "#0072B2"
const C_GREEN = "#009E73"
const C_LIGHT_BLUE = "#56B4E9"
const C_PINK = "#CC79A7"

const FIELD_SERIES = (linewidth=2, markerstrokewidth=0, markersize=2.5)
const ERR_SERIES   = (linewidth=2, markerstrokewidth=0, markersize=6)

const FIELD_STYLE = merge(FIELD_SERIES, (
    c=C_ORANGE, dpi=DPI, legend=false, xlabel=L"x",
    xguidefontsize=14, yguidefontsize=14,
    xtickfontsize=12, ytickfontsize=12,
))

const ERR_STYLE = merge(ERR_SERIES, (
    dpi=DPI, legend=false, xlabel=L"h",
    xguidefontsize=14, yguidefontsize=14,
    xtickfontsize=14, ytickfontsize=14,
    xscale=:log10, yscale=:log10,
    legendfontsize=14, fontfamily=:times,
))

outdir_for(test_case, alg) = joinpath(@__DIR__, "..", "images", "$(test_case)_$(alg)")

function run_label(method::AbstractString, N::Integer, ::Type{T},
                   birth_nodes::Bool, kill_nodes::Bool) where T
    safe(s) = replace(string(s), r"[^A-Za-z0-9_-]+" => "_")
    return string(safe(method), "_N", N, "_", safe(nameof(T)),
                  "_", birth_nodes ? "birth" : "nobirth",
                  "_", kill_nodes  ? "kill"  : "nokill")
end

function save_figure(p, label::AbstractString, outdir::AbstractString)
    mkpath(outdir)
    path = joinpath(outdir, label)
    png  = path * ".png"
    savefig(p, png)
    println("  saved: ", path)
    return path
end
