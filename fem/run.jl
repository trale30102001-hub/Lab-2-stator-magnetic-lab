include(joinpath(@__DIR__, "..", "src", "LabCore.jl"))
using .LabCore
include(joinpath(@__DIR__, "src", "material.jl"))
include(joinpath(@__DIR__, "src", "solver.jl"))
include(joinpath(@__DIR__, "src", "fields.jl"))
const HEAD = (
    "channel",
    "mesh",
    "sector_cells",
    "free_dofs",
    "steps_per_period",
    "Bm_model_T",
    "Pmodel_W",
    "Bm_exp_T",
    "Pexp_W",
    "Bm_error_pct",
    "P_error_pct",
    "B_rmse_T",
    "periodic_A_delta_Wbm",
    "max_newton_iterations",
    "max_final_update_Wbm",
    "steel_volume_m3",
)
function main()
    opt = parse_options(
        ARGS, ("--processed", "--material", "--output"); optional=("--cases", "--max-cycles")
    )
    processed = abspath(opt["--processed"])
    p = TOML.parsefile(opt["--material"])
    f = TOML.parsefile(joinpath(processed, "run_info.toml"))["frequency_Hz"]
    f == p["frequency_Hz"] ||
        error("Material fitted at another frequency; refit/validate before use")
    p["held_out_run"] in p["calibration_runs"] && error("Calibration/validation overlap")
    for (run, hash) in p["calibration_cycle_sha256"]
        bytes2hex(sha256(read(joinpath(processed, "cycle_run_$run.csv")))) == hash ||
            error("Calibration data changed")
    end
    bytes2hex(sha256(read(joinpath(processed, "configuration_used.toml")))) == p["config_sha256"] ||
        error("Configuration changed")
    g = p["geometry"]
    for (key, value) in (
        ("outer_diameter_mm", 490.0),
        ("slot_base_diameter_mm", 401.5),
        ("bore_diameter_mm", 330.0),
        ("steel_stack_mm", 2.0),
    )
        g[key] == value || error(
            "Fixed mesh requires $key=$value; rebuild geometry and solver for other dimensions"
        )
    end
    cases = split(
        get(
            opt,
            "--cases",
            "coarse:64:C3,medium:64:C3,fine:64:C3,fine:128:C3,fine:256:C3,fine:256:C4",
        ),
        ',',
    )
    out = abspath(opt["--output"])
    require_empty(out)
    rows = Any[]
    states = Dict{String,Vector{Float64}}()
    for spec in cases
        mesh, nt, ch = split(spec, ':')
        mesh in ("coarse", "medium", "fine") || error("Unknown mesh")
        c = parse(Int, replace(ch, "C" => ""))
        c in (3, 4) || error("Use C3 or C4")
        dir = joinpath(out, "$(mesh)_$(ch)_nt$nt")
        require_empty(dir)
        solved = solve_sector(
            mesh,
            c,
            parse(Int, nt),
            p,
            processed,
            dir;
            cycles=parse(Int, get(opt, "--max-cycles", "25")),
            initial_state=get(states, mesh, nothing),
        )
        states[mesh] = solved.state
        push!(rows, solved.row)
        field_svg(joinpath(dir, "cells_C$c.csv"), joinpath(dir, "field_C$c.svg"))
        csvwrite(joinpath(out, "convergence.csv"), HEAD, rows)
    end
    cp(opt["--material"], joinpath(out, "material_used.toml"))
    hashes = Dict{String,Any}()
    for file in (
        opt["--material"],
        joinpath(processed, "cycle_run_$(p["held_out_run"]).csv"),
        joinpath(@__DIR__, "src", "solver.jl"),
    )
        hashes[basename(file)] = bytes2hex(sha256(read(file)))
    end
    return open(
        io -> TOML.print(
            io,
            Dict(
                "frequency_Hz" => f,
                "held_out_run" => p["held_out_run"],
                "julia_version" => string(VERSION),
                "sha256" => hashes,
            );
            sorted=true,
        ),
        joinpath(out, "receipt.toml"),
        "w",
    )
end
main()
