const PX_PER_UNIT = 3

const C_ORANGE = "#E69F00"
const C_BLACK = "#000000"
const C_BLUE = "#0072B2"
const C_GREEN = "#009E73"
const C_LIGHT_BLUE = "#56B4E9"
const C_PINK = "#CC79A7"

const BASE_THEME = merge(theme_latexfonts(), Theme(; foregroundcolor = C_BLACK))

const AXIS_COMMON = (
    xlabelsize = 30, ylabelsize = 30,
    xticklabelsize = 24, yticklabelsize = 24,
    spinewidth = 2,
    topspinevisible = false, rightspinevisible = false,
    xgridvisible = false, ygridvisible = false,
)

const FIELD_THEME = merge(BASE_THEME, Theme(;
    Axis = AXIS_COMMON,
    Lines = (linewidth = 2,),
))

const ERR_THEME = merge(BASE_THEME, Theme(;
    Axis = merge(AXIS_COMMON, (xscale = log10, yscale = log10)),
    ScatterLines = (markersize = 20, strokewidth = 0, linewidth = 4),
    Legend = (
        labelsize = 30, labelfont = "Times New Roman",
        markersize = 20, linewidth = 4, patchsize = (50, 20),
        tellwidth = false, nbanks = 2,
    ),
    Text = (fontsize = 30,),
))

outdir_for(test_case, alg) = joinpath(@__DIR__, "..", "images", "$(test_case)_$(alg)")

function run_label(method::AbstractString, N::Integer, ::Type{T}) where T
    safe(s) = replace(string(s), r"[^A-Za-z0-9_-]+" => "_")
    return string(safe(method), "_N", N, "_", safe(nameof(T)))
end

function save_figure(fig, label::AbstractString, outdir::AbstractString)
    mkpath(outdir)
    path = joinpath(outdir, label)
    save(path * ".png", fig; px_per_unit = PX_PER_UNIT)
    println("  saved: ", path)
    return path
end
