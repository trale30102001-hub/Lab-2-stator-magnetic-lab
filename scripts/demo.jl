# Analytical synthetic data test the numerical workflow, not the physical stator.
include(joinpath(@__DIR__, "..", "src", "LabCore.jl"))
using .LabCore
opt = parse_options(ARGS, ("--output",))
out = abspath(opt["--output"])
require_empty(out)
configfile = joinpath(ROOT, "config", "stator.toml")
cfg = load_config(configfile)
g, w = cfg["geometry"], cfg["windings"]
S = (g["outer_diameter_mm"] - g["slot_base_diameter_mm"]) * g["steel_stack_mm"] * 1e-6 / 2
ell = pi * (g["outer_diameter_mm"] + g["slot_base_diameter_mm"]) * 1e-3 / 2
summaries, expected = String[], Any[]
for f in (20.0, 40.0, 60.0)
    raw = joinpath(out, "raw", string(Int(f)))
    mkpath(raw)
    for (run, Bm) in enumerate((0.4, 0.8, 1.2))
        t = collect(range(0, 3 / f; length=12001))
        B = Bm * sin.(2pi * f * t)
        dB = 2pi * f * Bm * cos.(2pi * f * t)
        # Explicit toy law H=a*B+eta*dB/dt. Coefficients are not steel-2412 data.
        H = 100B + 0.1dB
        I = H * ell / w["excitation_turns"]
        u3 = -w["pickup_C3_turns"] * S * dB
        u4 = -w["pickup_C4_turns"] * S * dB
        u1 = w["excitation_resistance_ohm"] * I + w["excitation_turns"] * S * dB
        for (c, y) in enumerate((u1, I, u3, u4))
            write_lab_mat(
                joinpath(raw, "SYNTHETIC_C$(c)_$run.mat"),
                Dict("C$(c)_time" => t, "C$(c)_data" => y, "Vertical_unit" => c == 2 ? "A" : "V"),
            )
        end
        push!(expected, (f, run, Bm, 2pi^2 * 0.1 * f^2 * Bm^2 * S * ell))
    end
    dest = joinpath(out, "processed", string(Int(f)))
    process_directory(raw, f, configfile, dest)
    push!(summaries, joinpath(dest, "summary.csv"))
end
compare_frequencies(summaries, 1.0, joinpath(out, "comparison"))
csvwrite(
    joinpath(out, "synthetic_exact.csv"), ("frequency_Hz", "run", "Bm_T", "P_exact_W"), expected
)
write(
    joinpath(out, "SYNTHETIC.txt"),
    "Analytical teaching data only. Not laboratory measurements or validated steel parameters.\n",
)
println("Demo completed: $out")
