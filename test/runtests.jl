using Test, TOML
include(joinpath(@__DIR__, "..", "src", "LabCore.jl"))
using .LabCore
cfg = load_config(joinpath(ROOT, "config", "stator.toml"))
S = 8.85e-5;
ell = pi * (0.490 + 0.4015) / 2;
N = 672
@testset "Physical identities, units and frequency input" begin
    for f in (23.0, 67.0), Bm in (0.4, 1.2)
        t = collect(range(0, 3 / f; length=12001))
        b = Bm * sin.(2pi * f * t)
        db = 2pi * f * Bm * cos.(2pi * f * t)
        h = 100b + 0.1db
        i = h * ell / N
        u = -5S * db
        u1 = 2.2i + N * S * db
        v = process_cycle(t, [u1, i, u, u], f, cfg)
        r = v.results[1]
        exact = 2pi^2 * 0.1 * f^2 * Bm^2 * S * ell
        @test r.Bm ≈ Bm rtol = 2e-6
        @test r.Ploop ≈ exact rtol = 2e-6
        @test r.Pbalance ≈ exact rtol = 2e-6
        @test r.Ploop_signed ≈ -r.Ppickup_signed rtol = 2e-6
        dc = process_cycle(t, [u1, i .+ 0.02, u, u], f, cfg).results[1]
        @test dc.Imean ≈ 0.02 atol = 1e-10
        @test_throws ErrorException process_cycle(t, [u1, i, u, u], 0, cfg)
    end
end
@testset "Interpolation refuses extrapolation" begin
    @test LabCore.loss_at([0.5, 1.5], [1.0, 3.0], 1.0) == (2.0, 0.5, 1.5, "interpolated")
    @test isnan(first(LabCore.loss_at([0.5, 0.9], [1.0, 3.0], 1.0)))
    @test_throws ErrorException LabCore.loss_at([0.5, 0.5], [1.0, 2.0], 0.5)
end
@testset "MAT round trip, current units and guarded outputs" begin
    mktempdir() do root
        raw = joinpath(root, "raw")
        mkpath(raw)
        f = 40.0
        t = collect(range(0, 3 / f; length=1201))
        b = sin.(2pi * f * t)
        db = 2pi * f * cos.(2pi * f * t)
        i = (100b + 0.1db) * ell / N
        u = -5S * db
        u1 = 2.2i + N * S * db
        for (c, y) in enumerate((u1, 0.1i, u, u))
            p = joinpath(raw, "test_C$(c)_1.mat")
            write_lab_mat(p, Dict("C$(c)_time" => t, "C$(c)_data" => y, "Vertical_unit" => "V"))
            @test read_lab_mat(p)["C$(c)_data"] == y
        end
        conf = deepcopy(cfg)
        conf["channels"]["current_sensitivity_V_per_A"] = 0.1
        p = joinpath(root, "config.toml")
        open(io -> TOML.print(io, conf), p, "w")
        rows = process_directory(raw, f, p, joinpath(root, "processed"))
        @test rows[1][19] ≈ sqrt(sum(i .^ 2) / length(i)) rtol = 0.01
        @test_throws ErrorException process_directory(raw, f, p, joinpath(root, "processed"))
        rm(joinpath(raw, "test_C4_1.mat"))
        @test_throws ErrorException process_directory(raw, f, p, joinpath(root, "missing"))
    end
end

@testset "Single-mode plots remain finite" begin
    mktempdir() do dir
        file = joinpath(dir, "one_point.svg")
        svg_chart(
            file,
            [(x=[1.0], y=[0.0], color="#1769aa", label="one mode", labels=["1"])];
            title="test",
            xlabel="Bm, T",
            ylabel="P, W",
            point_labels=true,
        )
        text = read(file, String)
        @test !occursin("NaN", text)
        @test !occursin("Inf", text)
    end
end
