include(joinpath(@__DIR__, "..", "src", "LabCore.jl"))
using .LabCore
function main()
    opt = parse_options(ARGS, ("--input", "--frequency", "--config", "--output"))
    return process_directory(
        opt["--input"], parse(Float64, opt["--frequency"]), opt["--config"], opt["--output"]
    )
end
main()
