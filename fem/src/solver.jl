# Physical 2D 48-slot stator model, four-slot symmetry sector.
# Geometry/source approximations and material limitations are documented in docs/MODEL.md.
using Gridap, GridapGmsh, LinearAlgebra, Printf
using Gridap.Geometry: get_face_mask, get_face_labeling
BLAS.set_num_threads(1)
const MU0 = 4pi * 1e-7
const ID2 = TensorValue(1.0, 0.0, 0.0, 1.0)
function solve_sector(
    mesh, c, nt, parameters, processed, out; cycles=25, snapshot_fraction=0.5, initial_state=nothing
)
    p = parameters
    f = p["frequency_Hz"]
    N1 = p["windings"]["excitation_turns"]
    ell = pi * (0.490 + 0.4015) / 2
    volume = pi * (0.245^2 - 0.20075^2) * 0.002
    c in (3, 4) || error("Channel must be 3 or 4")
    nt > 2p["harmonics"] || error("Time grid cannot resolve the fitted harmonics")
    a1, a3, a7, a15, hc, eta = p["C$c"]["coefficients"]
    mat = GmshDiscreteModel(joinpath(@__DIR__, "..", "meshes", "sector_$mesh.msh"))
    Ω = Triangulation(mat)
    dΩ = Measure(Ω, 4)
    labels = get_face_labeling(mat)
    cf(tag) = CellField(Float64.(get_face_mask(labels, tag, 2)), Ω)
    sy = cf("yoke")
    st = sy + cf("teeth")
    air = 1 - st
    jp = cf("coil_plus") / (pi * (0.160^2 - 0.150^2))
    jm = cf("coil_minus") / (pi * (0.260^2 - 0.250^2))
    basis = ReferenceFE(lagrangian, Float64, 1)
    V = TestFESpace(mat, basis; conformity=:H1, dirichlet_tags="outer_boundary")
    U = TrialFESpace(V, 0.0)
    initial = isnothing(initial_state) ? zeros(num_free_dofs(V)) : copy(initial_state)
    length(initial) == num_free_dofs(V) || error("Initial-state DOF mismatch")
    println(
        "INITIAL_STATE ", isnothing(initial_state) ? "zero" : "previous solved case on same mesh"
    )
    flush(stdout)
    prev = FEFunction(U, initial)
    heldout = p["held_out_run"]
    tt, ii, bexp, _ = fourier_cycle(processed, heldout, c, f; n=nt, harmonics=p["harmonics"])
    dt = 1 / (f * nt)
    function elast(g)
        r = norm(g)
        return (a1 + a3 * r^2 + a7 * r^6 + a15 * r^14) * g
    end
    function jacel(g)
        r = norm(g)
        return (a1 + a3 * r^2 + a7 * r^6 + a15 * r^14) * ID2 +
               (2a3 + 6a7 * r^4 + 14a15 * r^12) * (g ⊗ g)
    end
    function diss(v)
        s = norm(v)
        return s < 1e-12 ? (eta + hc / 5) * v : (eta + hc * tanh(s / 5) / s) * v
    end
    function jacdis(v)
        s = norm(v)
        s < 1e-8 && return (eta + hc / 5) * ID2
        z = tanh(s / 5)
        return (eta + hc * z / s) * ID2 + hc * ((1 - z * z) * s / 5 - z) / s^3 * (v ⊗ v)
    end
    bavg = zeros(nt + 1)
    powers = zeros(nt + 1)
    periodic = Inf
    last_guess = nothing
    last_residual = nothing
    maxit = 0
    worst = 0.0
    snapshot_index =
        snapshot_fraction === nothing ? argmax(abs.(ii)) : round(Int, snapshot_fraction * nt) + 1
    fielddata = nothing
    cycle_history = Any[]
    # e_theta dot curl(A) = -e_r dot grad(A).
    er = CellField(x -> VectorValue(x[1], x[2]) / max(hypot(x[1], x[2]), 1e-12), Ω)
    invr = CellField(x -> 1 / max(hypot(x[1], x[2]), 1e-12), Ω)
    area_s = sum(∫(st) * dΩ)
    for cycle in 1:cycles
        guess = copy(get_free_dof_values(prev))
        for k in 1:nt
            cur = FEFunction(U, copy(get_free_dof_values(prev)))
            gprev = ∇(prev)
            src = N1 * ii[k + 1] * (jp - jm)
            ok = false
            for it in 1:60
                g = ∇(cur)
                vel = (g - gprev) / dt
                flux = air / MU0 * g + st * ((elast ∘ g) + (diss ∘ vel))
                tang = air / MU0 * ID2 + st * ((jacel ∘ g) + (jacdis ∘ vel) / dt)
                af(du, v) = ∫(∇(v) ⋅ (tang ⋅ ∇(du))) * dΩ
                lf(v) = ∫(v * src - ∇(v) ⋅ flux) * dΩ
                delta = solve(AffineFEOperator(af, lf, U, V))
                dv = get_free_dof_values(delta)
                # Safeguard Newton steps with the convex incremental potential.
                if maximum(abs, dv) >= 1e-11
                    stable_logcosh(x) = abs(x) + log1p(exp(-2abs(x))) - log(2.0)
                    energy_steel(g, gp) =
                        a1 * dot(g, g) / 2 +
                        a3 * norm(g)^4 / 4 +
                        a7 * norm(g)^8 / 8 +
                        a15 * norm(g)^16 / 16 +
                        eta * norm(g - gp)^2 / (2dt) +
                        hc * 5dt * stable_logcosh(norm(g - gp) / (5dt))
                    function energy(u)
                        gu = ∇(u)
                        return sum(
                            ∫(
                                air / (2MU0) * (gu ⋅ gu) + st * (energy_steel ∘ (gu, gprev)) -
                                src * u,
                            ) * dΩ,
                        )
                    end
                    E = energy(cur)
                    slope = sum(∫(∇(delta) ⋅ flux - delta * src) * dΩ)
                    lambda = 1.0
                    accepted = false
                    for ls in 1:22
                        trial = FEFunction(U, get_free_dof_values(cur) + lambda * dv)
                        if energy(trial) <= E + 1e-4 * lambda * slope + 1e-13 * max(1.0, abs(E))
                            cur = trial
                            accepted = true
                            break
                        end
                        lambda /= 2
                    end
                    accepted || error("Line search failed")
                else
                    cur = FEFunction(U, get_free_dof_values(cur) + dv)
                end
                if maximum(abs, dv) < 1e-11
                    ok = true
                    maxit = max(maxit, it)
                    worst = max(worst, maximum(abs, dv))
                    break
                end
            end
            ok || error("Newton did not converge: $mesh C$c nt=$nt cycle=$cycle step=$k")
            g = ∇(cur)
            vel = (g - gprev) / dt
            bavg[k + 1] = sum(∫(-sy * (er ⋅ g) * invr) * dΩ) / ((pi / 6) * (0.245 - 0.20075))
            powers[k + 1] = 12 * 0.002 * sum(∫(st * ((diss ∘ vel) ⋅ vel)) * dΩ)
            if k + 1 == snapshot_index
                fielddata = cur
            end
            prev = cur
        end
        state = get_free_dof_values(prev)
        residual = state - guess
        periodic = maximum(abs, residual)
        push!(cycle_history, (cycle, periodic, maxit, worst))
        println("CYCLE $mesh C$c nt=$nt cycle=$cycle delta_A=$periodic")
        flush(stdout)
        periodic < 1e-8 && break
        nextguess = copy(state)
        # One-memory secant/Anderson extrapolation changes only the next initial guess.
        # Acceptance always uses the actual end-minus-start state of a full solved period.
        if last_residual !== nothing
            df = residual - last_residual
            dx = guess - last_guess
            den = dot(df, df)
            if den > 1e-30
                gamma = dot(df, residual) / den
                proposal = state - gamma * (dx + df)
                if isfinite(gamma) &&
                    abs(gamma) < 4 &&
                    all(isfinite, proposal) &&
                    norm(proposal - state) <= 4norm(residual)
                    nextguess = proposal
                    println("PERIOD INITIAL-GUESS EXTRAPOLATION gamma=", gamma)
                    flush(stdout)
                end
            end
        end
        last_guess = guess
        last_residual = copy(residual)
        prev = FEFunction(U, nextguess)
    end
    @assert periodic < 1e-8 "Periodic state has not settled"
    bavg[1] = bavg[end]
    powers[1] = powers[end]
    P = f * trapz(tt, powers)
    Bm = (maximum(bavg) - minimum(bavg)) / 2
    Pexp = f * volume * abs(trapz(bexp, N1 .* ii / ell))
    Bme = (maximum(bexp) - minimum(bexp)) / 2
    rmse = sqrt(sum(abs2, bavg - bexp) / length(tt))
    csvwrite(
        joinpath(out, "cycle_history.csv"),
        ("cycle", "periodic_A_delta_Wbm", "max_newton_iterations", "max_final_update_Wbm"),
        cycle_history,
    )
    csvwrite(
        joinpath(out, "waveform_C$c.csv"),
        ("time_s", "current_A", "B_experiment_T", "B_2D_T", "P_inst_W"),
        zip(tt, ii, bexp, bavg, powers),
    )
    rot(g) = VectorValue(g[2], -g[1])
    cells = Gridap.Geometry.get_cell_coordinates(Ω)
    areas = Gridap.CellData.get_array(∫(1) * dΩ)
    intB = Gridap.CellData.get_array(∫(rot ∘ ∇(fielddata)) * dΩ)
    intS = Gridap.CellData.get_array(∫(st) * dΩ)
    open(joinpath(out, "cells_C$c.csv"), "w") do io
        println(io, "x1,y1,x2,y2,x3,y3,steel,Bx_T,By_T")
        for idx in eachindex(areas)
            xy = cells[idx]
            bb = intB[idx] / areas[idx]
            println(
                io,
                join(
                    (
                        xy[1][1],
                        xy[1][2],
                        xy[2][1],
                        xy[2][2],
                        xy[3][1],
                        xy[3][2],
                        intS[idx] / areas[idx],
                        bb[1],
                        bb[2],
                    ),
                    ',',
                ),
            )
        end
    end
    writevtk(
        Ω,
        joinpath(out, "field_$(mesh)_C$c");
        cellfields=["A_Wb_m" => fielddata, "B_T" => rot ∘ ∇(fielddata), "steel" => st],
    )
    # Compare observable AC induction without optimizing a phase or amplitude shift.
    be = bexp .- (maximum(bexp) + minimum(bexp)) / 2
    bm = bavg .- (maximum(bavg) + minimum(bavg)) / 2
    for (name, x, xlabel) in
        (("BH", N1 .* ii / ell, "H = N1 I / ell, A/m"), ("Bt", tt * 1000, "t, ms"))
        svg_chart(
            joinpath(out, "model_$(name)_C$c.svg"),
            [
                (x=x, y=be, color="#1769aa", label="held-out experiment"),
                (x=x, y=bm, color="#b85a16", label="Gridap model"),
            ];
            title="f=$f Hz | held-out run $heldout | C$c",
            xlabel=xlabel,
            ylabel="B, T",
            wide_labels=true,
        )
    end
    csvwrite(
        joinpath(out, "observable_C$c.csv"),
        ("time_s", "current_A", "B_experiment_T", "B_model_T"),
        zip(tt, ii, be, bm),
    )

    row = (
        c,
        mesh,
        num_cells(Ω),
        num_free_dofs(V),
        nt,
        Bm,
        P,
        Bme,
        Pexp,
        100 * (Bm / Bme - 1),
        100 * (P / Pexp - 1),
        rmse,
        periodic,
        maxit,
        worst,
        12 * area_s * 0.002,
    )
    println("RESULT ", join(row, ','))
    flush(stdout)
    return (row=row, state=copy(get_free_dof_values(prev)))
end
