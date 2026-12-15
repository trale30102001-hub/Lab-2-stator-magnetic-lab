include(joinpath(@__DIR__, "..", "src", "LabCore.jl"))
using .LabCore
include(joinpath(@__DIR__, "src", "material.jl"))
opt = parse_options(
    ARGS, ("--processed", "--runs", "--held-out", "--output"); optional=("--harmonics",)
)
fit_material(
    opt["--processed"],
    parse.(Int, split(opt["--runs"], ',')),
    parse(Int, opt["--held-out"]),
    opt["--output"];
    harmonics=parse(Int, get(opt, "--harmonics", "15")),
)
