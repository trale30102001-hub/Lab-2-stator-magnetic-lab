# Effective isotropic dynamic material law. It is not a manufacturer B-H curve.
using LinearAlgebra, TOML, SHA
function positive_fit(X, y)
    scales = [max(norm(col), eps()) for col in eachcol(X)]
    Z = X ./ permutedims(scales)
    best, score = zeros(size(X, 2)), norm(y)
    for mask in 1:(2 ^ size(X, 2) - 1)
        ids = findall(j -> (mask >> (j - 1)) & 1 == 1, 1:size(X, 2))
        a = Z[:, ids] \ y
        minimum(a) < 0 && continue
        e = norm(Z[:, ids] * a - y)
        if e < score
            best .= 0
            best[ids] = a ./ scales[ids]
            score = e
        end
    end
    return best, score / sqrt(length(y))
end

function fourier_cycle(processed, run, c, f; n=1024, harmonics=15)
    header, d = read_numeric_csv(joinpath(processed, "cycle_run_$run.csv"))
    header == ["time_s", "u1_V", "I_A", "u_C3_V", "u_C4_V", "H_Am", "B_C3_T", "B_C4_T"] ||
        error("Cycle schema mismatch")
    size(d, 1) > 4harmonics || error("Not enough cycle samples for Fourier representation")
    # Fit at most 5000 uniformly selected samples. Endpoints included; no phase alignment.
    ids = unique(round.(Int, range(1, size(d, 1); length=min(5000, size(d, 1)))))
    phase = 2pi * f * (d[ids, 1] .- d[1, 1])
    design(p) = hcat(ones(length(p)), [fn.(k .* p) for k in 1:harmonics for fn in (cos, sin)]...)
    cb = design(phase) \ d[ids, c + 4]
    ci = design(phase) \ d[ids, 3]
    tt = collect(range(0, 1 / f; length=n + 1))
    ph = 2pi * f * tt
    b = design(ph) * cb
    i = design(ph) * ci
    db =
        hcat(
            zeros(length(ph)),
            [
                sg * k * 2pi * f .* fn.(k .* ph) for k in 1:harmonics for
                (fn, sg) in ((sin, -1), (cos, 1))
            ]...,
        ) * cb
    return tt, i, b, db
end

function fit_material(processed, runs, heldout, out; harmonics=15)
    isempty(runs) && error("No calibration runs")
    heldout in runs && error("Held-out run must not be used for material identification")
    length(unique(runs)) == length(runs) || error("Duplicate calibration runs")
    1 <= harmonics <= 30 || error("Choose 1..30 Fourier harmonics")
    info = TOML.parsefile(joinpath(processed, "run_info.toml"))
    f = info["frequency_Hz"]
    config = load_config(joinpath(processed, "configuration_used.toml"))
    w, g = config["windings"], config["geometry"]
    ell = pi * (g["outer_diameter_mm"] + g["slot_base_diameter_mm"]) * 1e-3 / 2
    isfile(joinpath(processed, "cycle_run_$heldout.csv")) || error("Held-out cycle not found")
    require_empty(out)
    params = Dict{String,Any}(
        "frequency_Hz" => f,
        "calibration_runs" => runs,
        "held_out_run" => heldout,
        "harmonics" => harmonics,
        "law" => "H=a1*B+a3*|B|^2*B+a7*|B|^6*B+a15*|B|^14*B+Hc*tanh(dBdt/5)+eta*dBdt",
        "geometry" => g,
        "windings" => w,
        "config_sha256" => bytes2hex(sha256(read(joinpath(processed, "configuration_used.toml")))),
    )
    hashes = Dict(
        string(r) => bytes2hex(sha256(read(joinpath(processed, "cycle_run_$r.csv")))) for r in runs
    )
    params["calibration_cycle_sha256"] = hashes
    for c in 3:4
        XX, yy = Matrix{Float64}[], Vector{Float64}[]
        brange = Float64[]
        for run in runs
            t, i, b, db = fourier_cycle(processed, run, c, f; harmonics=harmonics)
            push!(XX, hcat(b, b .^ 3, b .^ 7, b .^ 15, tanh.(db / 5), db))
            push!(yy, w["excitation_turns"] * i / ell)
            append!(brange, b)
        end
        coeff, rmse = positive_fit(vcat(XX...), vcat(yy...))
        params["C$c"] = Dict(
            "coefficients" => coeff,
            "fit_H_rmse_Am" => rmse,
            "calibration_max_abs_B_T" => maximum(abs, brange),
        )
        println("FIT C$c H_RMSE=$rmse A/m")
    end
    open(io -> TOML.print(io, params; sorted=true), joinpath(out, "material.toml"), "w")
    return params
end
