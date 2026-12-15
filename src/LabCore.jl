module LabCore
using TOML, SHA, Printf, LinearAlgebra
include("matio.jl")
include("svg.jl")
include("processing.jl")
include("comparison.jl")
export process_directory,
    process_cycle,
    compare_frequencies,
    read_numeric_csv,
    csvwrite,
    svg_chart,
    read_lab_mat,
    write_lab_mat,
    load_config,
    trapz,
    interpolate,
    require_empty,
    parse_options,
    ROOT,
    VERSION_STRING
const ROOT = dirname(@__DIR__)
const VERSION_STRING = "1.0.0"
end
