# Render actual cell-average curl(A) from the solved mesh, not a decorative geometry.
function field_svg(csvfile, outfile)
    _, a = read_numeric_csv(csvfile)
    mag = sqrt.(a[:, 8] .^ 2 + a[:, 9] .^ 2)
    steel = a[:, 7] .> 0.5
    scale = max(maximum(mag[steel]), eps())
    xmin, xmax = extrema(a[:, [1, 3, 5]])
    ymin, ymax = extrema(a[:, [2, 4, 6]])
    fac = min(900 / (xmax - xmin), 480 / (ymax - ymin))
    px(x) = 80 + (x - xmin) * fac
    py(y) = 570 - (y - ymin) * fac
    function rgb(z)
        z = clamp(z, 0.0, 1.0)
        knots = ((30, 60, 150), (30, 180, 200), (245, 220, 70), (190, 35, 30))
        j = min(floor(Int, 3z) + 1, 3)
        q = 3z - (j - 1)
        v = round.(Int, (1 - q) .* collect(knots[j]) + q .* collect(knots[j + 1]))
        return "rgb($(join(v,',')))"
    end
    open(outfile, "w") do io
        println(
            io,
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"1100\" height=\"720\" viewBox=\"0 0 1100 720\"><rect width=\"1100\" height=\"720\" fill=\"white\"/>",
        )
        println(
            io,
            "<g font-family=\"DejaVu Sans\" font-size=\"22\"><text x=\"550\" y=\"35\" text-anchor=\"middle\">Gridap | cell-average |B| in steel, T</text>",
        )
        for (k, r) in enumerate(eachrow(a))
            points = join(["$(px(r[j])),$(py(r[j+1]))" for j in (1, 3, 5)], ' ')
            col = steel[k] ? rgb(mag[k] / scale) : "#f2f2f2"
            println(
                io,
                "<polygon points=\"$points\" fill=\"$col\" stroke=\"$col\" stroke-width=\"0.15\"/>",
            )
        end
        for k in 0:99
            println(
                io,
                "<rect x=\"$(80+9k)\" y=\"620\" width=\"9.2\" height=\"20\" fill=\"$(rgb(k/99))\"/>",
            )
        end
        for k in 0:4
            println(
                io,
                "<text x=\"$(80+225k)\" y=\"670\" text-anchor=\"middle\">$(@sprintf("%.3g",scale*k/4))</text>",
            )
        end
        return println(
            io,
            "<text x=\"550\" y=\"704\" text-anchor=\"middle\" font-size=\"18\">Fixed phase t/T=0.5; local field is a prediction, not a direct measurement.</text></g></svg>",
        )
    end
end

# P1 triangular curl(A) is constant on each cell; evaluate at identical interior points.
function probe_field(file::AbstractString, x, y)
    _, a = read_numeric_csv(file)
    return probe_field(a, x, y)
end
function probe_field(a::AbstractMatrix, x, y)
    for r in eachrow(a)
        x1, y1, x2, y2, x3, y3 = r[1:6]
        den = (y2 - y3) * (x1 - x3) + (x3 - x2) * (y1 - y3)
        abs(den) < 1e-20 && continue
        l1 = ((y2 - y3) * (x - x3) + (x3 - x2) * (y - y3)) / den
        l2 = ((y3 - y1) * (x - x3) + (x1 - x3) * (y - y3)) / den
        if min(l1, l2, 1 - l1 - l2) >= -1e-9
            r[7] > 0.5 || error("Probe is outside steel")
            return (r[8], r[9])
        end
    end
    return error("Field probe not found in mesh")
end
