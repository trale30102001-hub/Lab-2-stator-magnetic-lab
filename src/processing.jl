trapz(x, y) = sum(diff(x) .* (y[1:(end - 1)] + y[2:end]) / 2)
function interpolate(t, y, x)
    tol = 32eps(max(abs(first(t)), abs(last(t)), 1.0))
    first(t) - tol <= x <= last(t) + tol || error("Interpolation outside measured range")
    x = clamp(x, first(t), last(t))
    j = clamp(searchsortedlast(t, x), 1, length(t) - 1)
    return y[j] + (y[j + 1] - y[j]) * (x - t[j]) / (t[j + 1] - t[j])
end
function csvwrite(file, header, rows)
    open(file, "w") do io
        println(io, join(header, ','))
        for row in rows
            println(io, join(row, ','))
        end
    end
end
function read_numeric_csv(file)
    lines = readlines(file)
    length(lines) >= 2 || error("Empty numeric CSV: $file")
    header = split(first(lines), ',')
    rows = [parse.(Float64, split(line, ',')) for line in lines[2:end] if !isempty(strip(line))]
    all(row -> length(row) == length(header), rows) || error("CSV column count mismatch")
    return header, reduce(vcat, permutedims.(rows))
end
function require_empty(dir)
    isdir(dir) &&
        !isempty(readdir(dir)) &&
        error("Output exists and is not empty: $dir. Choose a new output directory.")
    return mkpath(dir)
end
function parse_options(args, required; optional=())
    iseven(length(args)) || error("Each --option needs a value")
    keys = args[1:2:end]
    length(unique(keys)) == length(keys) || error("Repeated option")
    all(startswith.(keys, "--")) || error("Expected --option VALUE")
    opt = Dict(args[k] => args[k + 1] for k in 1:2:length(args))
    all(key -> key in (required..., optional...), keys) || error("Unknown command-line option")
    for key in required
        haskey(opt, key) || error("Missing $key")
    end
    return opt
end
function load_config(file)
    cfg = TOML.parsefile(file)
    g, w, c = cfg["geometry"], cfg["windings"], cfg["channels"]
    g["outer_diameter_mm"] > g["slot_base_diameter_mm"] > g["bore_diameter_mm"] > 0 ||
        error("Invalid stator diameters")
    g["steel_stack_mm"] > 0 || error("Invalid steel stack thickness")
    for key in ("excitation_turns", "pickup_C3_turns", "pickup_C4_turns")
        isfinite(w[key]) && w[key] > 0 && isinteger(w[key]) || error("Invalid turns: $key")
    end
    isfinite(w["excitation_resistance_ohm"]) && w["excitation_resistance_ohm"] >= 0 ||
        error("Invalid resistance")
    isfinite(c["time_scale_to_seconds"]) && c["time_scale_to_seconds"] > 0 ||
        error("Invalid time scale")
    get(c, "pickup_signals_are_induced_voltages", false) ||
        error("This processor expects induced voltages, not already integrated signals")
    for j in 1:4
        gain, polarity = c["C$(j)_physical_gain"], c["C$(j)_polarity"]
        isfinite(gain) && gain > 0 || error("Invalid C$j physical gain")
        polarity in (-1, 1) || error("C$j polarity must be +1 or -1")
    end
    return cfg
end

"""Process a central nominal period without subtracting current DC or fitting phase/amplitude.

Voltages/currents must already be in SI with verified physical scaling. Voltage
mean removal is an explicit drift correction, not proof of periodic steady state.
"""
function process_cycle(t, ys, f, cfg; start=nothing)
    isfinite(f) && f > 0 || error("Frequency must be finite and positive")
    length(t) >= 3 && all(isfinite, t) && all(diff(t) .> 0) || error("Invalid time axis")
    length(ys) == 4 && all(y -> length(y) == length(t) && all(isfinite, y), ys) ||
        error("Invalid four-channel data")
    T = 1 / f
    last(t) - first(t) >= T || error("Record shorter than one supplied-frequency period")
    a = isnothing(start) ? (first(t) + last(t) - T) / 2 : start
    b = a + T
    ids = findall(x -> a < x < b, t)
    tt = [a; t[ids]; b]
    length(tt) >= 17 || error("Fewer than 16 intervals per period; insufficient resolution")
    y = [[interpolate(t, u, a); u[ids]; interpolate(t, u, b)] for u in ys]
    g, w = cfg["geometry"], cfg["windings"]
    S = (g["outer_diameter_mm"] - g["slot_base_diameter_mm"]) * g["steel_stack_mm"] * 1e-6 / 2
    ell = pi * (g["outer_diameter_mm"] + g["slot_base_diameter_mm"]) * 1e-3 / 2
    N1 = w["excitation_turns"]
    H = N1 .* y[2] / ell
    pin = trapz(tt, y[1] .* y[2]) / T
    pcu = w["excitation_resistance_ohm"] * trapz(tt, y[2] .^ 2) / T
    results, Bs = Any[], Vector{Float64}[]
    for (j, c) in enumerate(3:4)
        N = w["pickup_C$(c)_turns"]
        offset = trapz(tt, y[c]) / T
        uc = y[c] .- offset
        q = [0.0; cumsum(-diff(tt) .* (uc[1:(end - 1)] + uc[2:end]) / 2)]
        B = q / (N * S)
        B .-= (maximum(B) + minimum(B)) / 2
        push!(Bs, B)
        signed = f * S * ell * trapz(B, H)
        pickup = (N1 / N) * trapz(tt, y[2] .* uc) / T
        raw_drift = -trapz(tt, y[c]) / (N * S)
        push!(
            results,
            (
                channel=c,
                N_pickup=N,
                S=S,
                ell=ell,
                Bm=(maximum(B) - minimum(B)) / 2,
                Ha=(maximum(H) - minimum(H)) / 2,
                Ploop=abs(signed),
                Ploop_signed=signed,
                Ppickup_signed=pickup,
                Pin=pin,
                Pcu=pcu,
                Pbalance=pin - pcu,
                u_offset=offset,
                B_raw_drift=raw_drift,
                q_closure=q[end],
                Imean=trapz(tt, y[2]) / T,
                Irms=sqrt(trapz(tt, y[2] .^ 2) / T),
            ),
        )
    end
    return (t=tt, y=y, H=H, Bs=Bs, results=results)
end

const SUMMARY_COLUMNS = (
    "frequency_Hz",
    "run",
    "channel",
    "N_pickup",
    "S_m2",
    "ell_m",
    "Bm_T",
    "Ha_Am",
    "Ploop_W",
    "Ploop_signed_W",
    "Ppickup_signed_W",
    "Pin_W",
    "Pcu_W",
    "Pbalance_W",
    "u_offset_V",
    "B_raw_drift_T",
    "q_closure_Vs",
    "Imean_A",
    "Irms_cycle_A",
)
function summary_row(f, run, r)
    return (
        f,
        run,
        r.channel,
        r.N_pickup,
        r.S,
        r.ell,
        r.Bm,
        r.Ha,
        r.Ploop,
        r.Ploop_signed,
        r.Ppickup_signed,
        r.Pin,
        r.Pcu,
        r.Pbalance,
        r.u_offset,
        r.B_raw_drift,
        r.q_closure,
        r.Imean,
        r.Irms,
    )
end
function process_directory(src, f, configfile, out)
    isfinite(f) && f > 0 || error("Frequency must be finite and positive")
    cfg = load_config(configfile)
    groups = Dict{Int,Dict{Int,String}}()
    for name in readdir(src)
        m = match(r"_C([1-4])_([0-9]+)\.mat$", name)
        m === nothing && continue
        c, run = parse.(Int, m.captures)
        group = get!(groups, run, Dict{Int,String}())
        haskey(group, c) && error("Duplicate C$c, run $run")
        group[c] = joinpath(src, name)
    end
    isempty(groups) && error("No *_C1_1.mat ... *_C4_N.mat files in $src")
    all(g -> sort(collect(keys(g))) == [1, 2, 3, 4], values(groups)) ||
        error("Each run must have four channels")
    require_empty(out)
    rows, inventory, quality = Any[], Any[], Any[]
    overview = Dict(3 => Any[], 4 => Any[])
    for run in sort(collect(keys(groups)))
        times, signals = Vector{Float64}[], Vector{Float64}[]
        for c in 1:4
            file = groups[run][c]
            d = read_lab_mat(file)
            t = d["C$(c)_time"] * cfg["channels"]["time_scale_to_seconds"]
            y = copy(d["C$(c)_data"])
            unit = d["Vertical_unit"]
            if c == 2
                if unit == "V"
                    k = get(cfg["channels"], "current_sensitivity_V_per_A", 0.0)
                    isfinite(k) && k > 0 || error("C2 is V: specify a verified current sensitivity")
                    y ./= k
                elseif unit != "A"
                    error("C2 unit must be A or V with known current sensitivity")
                end
            else
                unit == "V" || error("C$c must be in V, got $unit")
            end
            y .*= cfg["channels"]["C$(c)_physical_gain"] * cfg["channels"]["C$(c)_polarity"]
            push!(times, t)
            push!(signals, y)
            push!(inventory, (run, c, length(t), unit, bytes2hex(sha256(read(file)))))
        end
        all(t -> t == times[1], times) || error("Channels have unequal time axes in run $run")
        t = times[1]
        v = process_cycle(t, signals, f, cfg)
        csvwrite(
            joinpath(out, "cycle_run_$run.csv"),
            ("time_s", "u1_V", "I_A", "u_C3_V", "u_C4_V", "H_Am", "B_C3_T", "B_C4_T"),
            zip(v.t .- first(v.t), v.y..., v.H, v.Bs...),
        )
        palette = ("#1769aa", "#b85a16", "#26844d", "#9b3989", "#565656")
        for c in 3:4
            r = v.results[c - 2]
            push!(rows, summary_row(f, run, r))
            series = (x=v.H, y=v.Bs[c - 2], color=palette[mod1(run, 5)], label="run $run, C$c")
            push!(overview[c], series)
            svg_chart(
                joinpath(out, "BH_run_$(run)_C$c.svg"),
                [series];
                title="B(H) | f=$f Hz | run $run",
                xlabel="H, A/m",
                ylabel="B, T",
                wide_labels=true,
            )
            spacing = maximum(diff(t)) / minimum(diff(t))
            closure = abs(r.B_raw_drift) / max(2r.Bm, eps())
            nperiods = floor(Int, (last(t) - first(t)) * f + 1e-9)
            bs, ps = Float64[], Float64[]
            for k in 0:(nperiods - 1)
                q = process_cycle(t, signals, f, cfg; start=first(t) + k / f).results[c - 2]
                push!(bs, q.Bm)
                push!(ps, q.Ploop)
            end
            relative_span(a) =
                if length(a) > 1
                    (maximum(a) - minimum(a)) / max(sum(abs, a) / length(a), eps())
                else
                    NaN
                end
            push!(
                quality,
                (
                    f,
                    run,
                    c,
                    length(v.t) - 1,
                    spacing,
                    nperiods,
                    closure,
                    relative_span(bs),
                    relative_span(ps),
                ),
            )
            closure > 0.05 && @warn "Large raw integration drift" run c closure
            relative_span(ps) > 0.05 &&
                @warn "Adjacent-period loss varies by >5%; inspect stationarity" run c
        end
        for (name, cs, unit) in (("u1", [1], "V"), ("u2", [3, 4], "V"), ("current", [2], "A"))
            for (window, tx, ys) in (("full", t, signals), ("cycle", v.t, v.y))
                series = [
                    (x=(tx .- first(tx)) * 1000, y=ys[c], color=palette[c], label="C$c") for c in cs
                ]
                svg_chart(
                    joinpath(out, "$(name)_$(window)_run_$run.svg"),
                    series;
                    title="$name(t) | f=$f Hz | run $run",
                    xlabel="t, ms",
                    ylabel=unit,
                    wide_labels=true,
                )
            end
        end
        println("PROCESSED f=$f Hz run=$run samples=$(length(t))")
    end
    csvwrite(joinpath(out, "summary.csv"), SUMMARY_COLUMNS, rows)
    csvwrite(
        joinpath(out, "input_inventory.csv"),
        ("run", "channel", "samples", "recorded_unit", "sha256"),
        inventory,
    )
    csvwrite(
        joinpath(out, "quality.csv"),
        (
            "frequency_Hz",
            "run",
            "channel",
            "intervals_per_cycle",
            "max_min_dt_ratio",
            "whole_periods",
            "raw_drift_to_Bpp",
            "Bm_period_relative_span",
            "P_period_relative_span",
        ),
        quality,
    )
    for c in 3:4
        svg_chart(
            joinpath(out, "BH_overview_C$c.svg"),
            overview[c];
            title="B(H), C$c | f=$f Hz",
            xlabel="H, A/m",
            ylabel="B, T",
            wide_labels=true,
        )
        for (name, key, xlab) in (("PB", 7, "Bm, T"), ("PH", 8, "Ha, A/m"))
            a = sort([r for r in rows if r[3] == c]; by=r -> r[key])
            series = [(
                x=[r[key] for r in a],
                y=[r[9] for r in a],
                color="#1769aa",
                label="C$c | f=$f Hz",
                labels=[string(r[2]) for r in a],
            )]
            svg_chart(
                joinpath(out, "$(name)_C$c.svg"),
                series;
                title="$name | f=$f Hz",
                xlabel=xlab,
                ylabel="P, W",
                wide_labels=true,
                point_labels=true,
            )
        end
    end
    cp(configfile, joinpath(out, "configuration_used.toml"))
    open(joinpath(out, "run_info.toml"), "w") do io
        return TOML.print(
            io,
            Dict(
                "frequency_Hz" => f,
                "input_directory" => abspath(src),
                "julia_version" => string(VERSION),
                "code_version" => VERSION_STRING,
                "runs" => length(groups),
                "period_rule" => "central nominal period; interpolated boundaries",
                "note" => "Voltage mean removed, current mean retained; no phase or amplitude fit",
            );
            sorted=true,
        )
    end
    return rows
end
