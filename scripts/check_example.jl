# Optional regression check against the included full-resolution 30 Hz summary.
# This does not substitute for inspecting the original MAT and measurement calibration.
include(joinpath(@__DIR__, "..", "src", "LabCore.jl"))
using .LabCore, Test
opt = parse_options(ARGS, ("--processed",))
head, a = read_numeric_csv(joinpath(opt["--processed"], "summary.csv"))
ref, b = read_numeric_csv(joinpath(ROOT, "examples", "measured_30Hz", "summary.csv"))
@test head == ref
@test size(a) == size(b)
a = a[sortperm([(r[1], r[2], r[3]) for r in eachrow(a)]), :]
b = b[sortperm([(r[1], r[2], r[3]) for r in eachrow(b)]), :]
@test a[:, 1:3] == b[:, 1:3]
@test a[:, [7, 8, 9]] ≈ b[:, [7, 8, 9]] rtol = 1e-10 atol = 1e-10
println("MATCH: full-resolution Bm, Ha and P for the included reference experiment")
