using Printf
function display_indices(x, y; bins=900)
    length(x) == length(y) || error("Plot dimensions differ")
    length(x) <= 4bins && return collect(eachindex(x))
    indices = Int[1, length(x)]
    for bin in 1:bins
        left = floor(Int, (bin - 1) * length(x) / bins) + 1
        right = floor(Int, bin * length(x) / bins)
        for signal in (x, y)
            interval = view(signal, left:right)
            push!(indices, left + argmin(interval) - 1)
            push!(indices, left + argmax(interval) - 1)
        end
    end
    return sort!(unique!(indices))
end

xml_escape(s) = replace(string(s), '&' => "&amp;", '<' => "&lt;", '>' => "&gt;", '"' => "&quot;")
number_label(x) = abs(x) < 1e-10 ? "0" : @sprintf("%.4g", x)

function svg_chart(
    path, series; title, xlabel, ylabel, point_labels=false, note="", wide_labels=false
)
    width, height = 1100, 720
    left, right, top, bottom = (wide_labels ? 230.0 : 150.0), 1040.0, 90.0, 585.0
    allx = vcat([s.x for s in series]...)
    ally = vcat([s.y for s in series]...)
    xmin, xmax = extrema(allx)
    ymin, ymax = extrema(ally)
    all(isfinite, allx) && all(isfinite, ally) || error("Non-finite plot data")
    dx = xmax > xmin ? xmax - xmin : 0.1max(abs(xmin), 1.0)
    dy = ymax > ymin ? ymax - ymin : 0.1max(abs(ymin), 1.0)
    xmin -= 0.08dx
    xmax += 0.12dx
    ymin -= 0.08dy
    ymax += 0.12dy
    if point_labels
        ymin = 0.0
    end
    px(x) = left + (x - xmin) / (xmax - xmin) * (right - left)
    py(y) = bottom - (y - ymin) / (ymax - ymin) * (bottom - top)
    open(path, "w") do io
        println(
            io,
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"$width\" height=\"$height\" viewBox=\"0 0 $width $height\">",
        )
        println(io, "<rect width=\"100%\" height=\"100%\" fill=\"white\"/>")
        println(io, "<g font-family=\"DejaVu Sans\" fill=\"#111827\">")
        println(
            io,
            "<text x=\"595\" y=\"42\" text-anchor=\"middle\" font-size=\"27\">$(xml_escape(title))</text>",
        )
        for fraction in range(0, 1; length=6)
            x = xmin + fraction * (xmax - xmin)
            y = ymin + fraction * (ymax - ymin)
            println(
                io,
                "<path d=\"M $(px(x)) $top V $bottom M $left $(py(y)) H $right\" stroke=\"#dfe4ea\" fill=\"none\"/>",
            )
            println(
                io,
                "<text x=\"$(px(x))\" y=\"620\" text-anchor=\"middle\" font-size=\"21\">$(number_label(x))</text>",
            )
            println(
                io,
                "<text x=\"$(left-15)\" y=\"$(py(y)+7)\" text-anchor=\"end\" font-size=\"21\">$(number_label(y))</text>",
            )
        end
        if xmin < 0 < xmax
            println(
                io,
                "<path d=\"M $(px(0)) $top V $bottom\" stroke=\"#a4afbd\" stroke-dasharray=\"6 5\"/>",
            )
        end
        if ymin < 0 < ymax
            println(
                io,
                "<path d=\"M $left $(py(0)) H $right\" stroke=\"#a4afbd\" stroke-dasharray=\"6 5\"/>",
            )
        end
        println(
            io,
            "<path d=\"M $left $top V $bottom H $right\" fill=\"none\" stroke=\"#222\" stroke-width=\"1.5\"/>",
        )
        for (j, signal) in enumerate(series)
            indices = display_indices(signal.x, signal.y)
            points = join(
                (@sprintf("%.3f,%.3f", px(signal.x[k]), py(signal.y[k])) for k in indices), ' '
            )
            dash = j == 2 ? " stroke-dasharray=\"9 5\"" : ""
            println(
                io,
                "<polyline points=\"$points\" fill=\"none\" stroke=\"$(signal.color)\" stroke-width=\"2\"$dash/>",
            )
            if point_labels
                for k in eachindex(signal.x)
                    println(
                        io,
                        "<circle cx=\"$(px(signal.x[k]))\" cy=\"$(py(signal.y[k]))\" r=\"5\" fill=\"$(signal.color)\"/>",
                    )
                    println(
                        io,
                        "<text x=\"$(px(signal.x[k])+12)\" y=\"$(py(signal.y[k])-10)\" font-size=\"23\">$(signal.labels[k])</text>",
                    )
                end
            end
            legend_y = 76 + 30j
            println(
                io,
                "<path d=\"M $(left+25) $legend_y H $(left+70)\" stroke=\"$(signal.color)\" stroke-width=\"3\"$dash/>",
            )
            println(
                io,
                "<text x=\"$(left+82)\" y=\"$(legend_y+7)\" font-size=\"21\">$(xml_escape(signal.label))</text>",
            )
        end
        println(
            io,
            "<text x=\"595\" y=\"665\" text-anchor=\"middle\" font-size=\"27\">$(xml_escape(xlabel))</text>",
        )
        println(
            io,
            "<text transform=\"translate(35 340) rotate(-90)\" text-anchor=\"middle\" font-size=\"27\">$(xml_escape(ylabel))</text>",
        )
        println(
            io,
            "<text x=\"595\" y=\"707\" text-anchor=\"middle\" font-size=\"19\">$(xml_escape(note))</text>",
        )
        return println(io, "</g></svg>")
    end
end
