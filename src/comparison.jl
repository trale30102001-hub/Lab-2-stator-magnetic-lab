"""Piecewise-linear loss interpolation, with no extrapolation and no fitted power law."""
function loss_at(B, P, target)
    isfinite(target) && target > 0 || error("Target B must be finite and positive")
    p = sortperm(B)
    x, y = B[p], P[p]
    length(x) >= 2 || return (NaN, NaN, NaN, "insufficient_points")
    all(diff(x) .> 0) ||
        error("Duplicate Bm values: resolve repeated measurements before interpolation")
    first(x) <= target <= last(x) || return (NaN, first(x), last(x), "outside_measured_range")
    j = clamp(searchsortedlast(x, target), 1, length(x) - 1)
    value = y[j] + (target - x[j]) * (y[j + 1] - y[j]) / (x[j + 1] - x[j])
    return (value, x[j], x[j + 1], "interpolated")
end

function compare_frequencies(files, target, out)
    isempty(files) && error("Supply at least one summary.csv")
    arrays = Matrix{Float64}[]
    for file in files
        header, data = read_numeric_csv(file)
        header == collect(SUMMARY_COLUMNS) || error("Unexpected summary schema: $file")
        push!(arrays, data)
    end
    all_data = vcat(arrays...)
    ids = [(r[1], r[2], r[3]) for r in eachrow(all_data)]
    length(unique(ids)) == length(ids) || error("Repeated frequency/run/channel combination")
    for key in (4, 5, 6)
        # Pickup turns may differ between C3 and C4, but not silently between frequencies.
        for c in 3:4
            values = all_data[all_data[:, 3] .== c, key]
            all(isapprox.(values, first(values); rtol=1e-10)) ||
                error("Inconsistent geometry/turns across inputs")
        end
    end
    require_empty(out)
    result = Any[]
    for c in 3:4
        series = Any[]
        palette = ("#1769aa", "#b85a16", "#26844d", "#9b3989", "#565656")
        for (j, f) in enumerate(sort(unique(all_data[:, 1])))
            a = all_data[(all_data[:, 1] .== f) .& (all_data[:, 3] .== c), :]
            isempty(a) && continue
            p = sortperm(a[:, 7])
            a = a[p, :]
            value, lo, hi, status = loss_at(a[:, 7], a[:, 9], target)
            push!(result, (f, c, target, value, lo, hi, status))
            push!(series, (x=a[:, 7], y=a[:, 9], color=palette[mod1(j, 5)], label="f=$f Hz"))
        end
        svg_chart(
            joinpath(out, "PB_multifrequency_C$c.svg"),
            series;
            title="P(Bm,f), C$c",
            xlabel="Bm, T",
            ylabel="P, W",
            wide_labels=true,
        )
        a = [r for r in result if r[2] == c && isfinite(r[4])]
        if !isempty(a)
            svg_chart(
                joinpath(out, "P_frequency_C$c.svg"),
                [(x=[r[1] for r in a], y=[r[4] for r in a], color="#1769aa", label="Bm=$target T")];
                title="P(f), C$c",
                xlabel="f, Hz",
                ylabel="P, W",
                wide_labels=true,
            )
        end
    end
    csvwrite(
        joinpath(out, "loss_at_target.csv"),
        (
            "frequency_Hz",
            "channel",
            "target_B_T",
            "P_W",
            "bracket_low_T",
            "bracket_high_T",
            "status",
        ),
        result,
    )
    csvwrite(joinpath(out, "all_summary.csv"), SUMMARY_COLUMNS, eachrow(all_data))
    println("Interpolation saved. NaN means unavailable, never extrapolated.")
    return result
end
