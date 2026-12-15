include(joinpath(@__DIR__, "..", "src", "LabCore.jl"))
using .LabCore, TOML, Printf
include(joinpath(@__DIR__, "src", "fields.jl"))
opt = parse_options(ARGS, ("--results", "--output"))
src, out = opt["--results"], opt["--output"];
require_empty(out)
lines = readlines(joinpath(src, "convergence.csv"));
head = split(first(lines), ',')
rows = [Dict(zip(head, split(line, ','))) for line in lines[2:end]]
value(r, key) = parse(Float64, r[key])
changes = Any[];
fields = Any[]
for c in 3:4
    branch = [r for r in rows if value(r, "channel") == c]
    for nt in sort(unique([value(r, "steps_per_period") for r in branch]))
        order = Dict("coarse" => 1, "medium" => 2, "fine" => 3)
        a = sort(
            [r for r in branch if value(r, "steps_per_period") == nt]; by=r -> order[r["mesh"]]
        )
        for j in 2:length(a)
            r, s = a[j - 1], a[j]
            for metric in ("Bm_model_T", "Pmodel_W")
                delta =
                    100abs(value(s, metric) - value(r, metric)) / max(abs(value(s, metric)), eps())
                push!(changes, (c, "mesh", r["mesh"], s["mesh"], Int(nt), Int(nt), metric, delta))
            end
        end
    end
    for mesh in ("coarse", "medium", "fine")
        a = sort([r for r in branch if r["mesh"] == mesh]; by=r -> value(r, "steps_per_period"))
        for j in 2:length(a)
            r, s = a[j - 1], a[j]
            for metric in ("Bm_model_T", "Pmodel_W")
                delta =
                    100abs(value(s, metric) - value(r, metric)) / max(abs(value(s, metric)), eps())
                push!(
                    changes,
                    (
                        c,
                        "time",
                        mesh,
                        mesh,
                        Int(value(r, "steps_per_period")),
                        Int(value(s, "steps_per_period")),
                        metric,
                        delta,
                    ),
                )
            end
        end
    end
    # Compare local vectors between cases sharing mesh or nt, not nearest centroids.
    pairs = Any[]
    for j in 1:length(branch), k in (j + 1):length(branch)
        r, s = branch[j], branch[k]
        same_nt = r["steps_per_period"] == s["steps_per_period"]
        same_mesh = r["mesh"] == s["mesh"]
        (same_nt || same_mesh) || continue
        push!(pairs, (r, s))
    end
    for (r, s) in pairs
        case(r) = "$(r["mesh"])_C$(c)_nt$(r["steps_per_period"])"
        dr, ds = joinpath(src, case(r)), joinpath(src, case(s))
        # Stored steps are integer strings in the solver CSV.
        _, ar = read_numeric_csv(joinpath(dr, "cells_C$c.csv"))
        _, ass = read_numeric_csv(joinpath(ds, "cells_C$c.csv"))
        difference = 0.0
        reference = 0.0
        for radius in (0.210, 0.225, 0.235), theta in range(2pi / 180, 28pi / 180; length=10)
            x, y = radius * cos(theta), radius * sin(theta)
            b = probe_field(ar, x, y)
            bb = probe_field(ass, x, y)
            difference += sum(abs2, collect(b) .- collect(bb))
            reference += sum(abs2, bb)
            push!(fields, (c, case(r), case(s), x, y, b..., bb...))
        end
        push!(
            changes,
            (
                c,
                "local_field",
                r["mesh"],
                s["mesh"],
                Int(value(r, "steps_per_period")),
                Int(value(s, "steps_per_period")),
                "vector_B_NRMSE",
                100sqrt(difference / max(reference, eps())),
            ),
        )
    end
end
csvwrite(
    joinpath(out, "refinement_changes.csv"),
    (
        "channel",
        "refinement",
        "mesh_from",
        "mesh_to",
        "nt_from",
        "nt_to",
        "metric",
        "relative_change_pct",
    ),
    changes,
)
csvwrite(
    joinpath(out, "field_probes.csv"),
    (
        "channel",
        "case_from",
        "case_to",
        "x_m",
        "y_m",
        "Bx_from_T",
        "By_from_T",
        "Bx_to_T",
        "By_to_T",
    ),
    fields,
)
# No fabricated pass mark: report evidence and the presence/absence of a refinement study.
state = Dict{String,Any}(
    "physical_accuracy_certified" => false, "local_field_experiment_available" => false
)
for c in 3:4
    a = [r for r in changes if r[1] == c]
    state["C$c"] = Dict(
        "has_mesh_comparison" => any(r -> r[2] == "mesh", a),
        "has_time_comparison" => any(r -> r[2] == "time", a),
        "has_local_field_comparison" => any(r -> r[2] == "local_field", a),
    )
end
open(io -> TOML.print(io, state; sorted=true), joinpath(out, "study_status.toml"), "w")
println(
    "Study tables written; inspect the refinement trends and experimental errors. No automatic 7/7 claim.",
)
