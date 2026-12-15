include(joinpath(@__DIR__, "..", "src", "LabCore.jl"))
using .LabCore
# Comma-separated paths must not themselves contain commas.
opt = parse_options(ARGS, ("--summaries", "--target-B", "--output"))
compare_frequencies(
    split(opt["--summaries"], ','), parse(Float64, opt["--target-B"]), opt["--output"]
)
