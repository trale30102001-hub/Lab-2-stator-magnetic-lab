# Physical Gridap model / Mô hình vật lý Gridap

## Scope

The supplied meshes describe one 30-degree sector of a 48-slot stator: four slots, yoke, teeth, bore/outside air, and homogenized excitation-current regions. The sector is repeated 12 times. This geometric sector angle is unrelated to the excitation frequency.

Fixed geometry: Do=490 mm, slot-base diameter=401.5 mm, bore=330 mm, steel stack=2 mm. Slot bottoms use R7; the slot-shoe transition and outside notches are geometric approximations. Excitation is homogenized in opposite annular current regions (r=150–160 mm and 250–260 mm), preserving total ampere-turns. It is not a conductor-by-conductor reconstruction of the physical winding.

`fem/src/mesh.jl` can regenerate meshes through Gmsh. Supplied .msh files allow use without rerunning meshing. The geometry is fixed deliberately; changing a TOML dimension does not silently deform a mesh.

## Equation

The unknown is scalar vector potential Az in m with Az units Wb/m. B=(∂Az/∂y, -∂Az/∂x). Air uses H=B/mu0; mu0=4*pi*1e-7 H/m.

In steel, an isotropic effective dynamic law is used:

`H = (a1+a3*|B|²+a7*|B|⁶+a15*|B|¹⁴)*B + Hc*tanh(|dB/dt|/v0)*unit(dB/dt) + eta*dB/dt`,

with v0=5 T/s, fixed as a model regularization parameter. In the 1D identification problem this is `H=a1*B+a3*B^3+a7*B^7+a15*B^15+Hc*tanh(dBdt/5)+eta*dBdt`.

Coefficients are constrained nonnegative by enumerating active subsets (six columns) with column scaling. The dissipative terms provide an effective dynamic loop; this is not a full Preisach/Jiles–Atherton memory model or an explicit lamination eddy-current solution. The regularization and law must be justified for any extrapolation. Units: a1 A/(m T), a3 A/(m T³), a7 A/(m T⁷), a15 A/(m T¹⁵), Hc A/m, eta A s/(m T).

The weak balance is assembled with first-order H1 elements; backward Euler discretizes the dynamic law. Newton updates use a safeguarded incremental-energy line search. The outer air boundary at r=320 mm has Az=0; the two radial sector edges use the natural symmetry condition. Boundary placement and homogenized sources are additional model uncertainties; mesh refinement alone does not remove them.

The first case on each mesh starts from zero. Later cases on the same mesh can use the previous solved periodic state as an initial guess, including between C3/C4. This in-memory reuse reduces settling time; it does not reuse result tables or bypass a new solve. Each case advances complete periods and checks periodicity again. A bounded one-memory extrapolation only changes the initial guess of the next period. Acceptance requires actual end-minus-start maximum nodal Az difference <1e-8 Wb/m. Newton update tolerance is 1e-11 Wb/m. These are numerical stopping criteria, not experimental accuracy limits.

## Identification and held-out mode

`fit.jl` reads processed cycles and fits current/induction with a fixed Fourier basis (default 15 harmonics). It does not align measured/modelled waveforms by optimizing phase or amplitude. Material identification uses only explicitly listed calibration runs. The held-out run is rejected if it appears in that list. SHA-256 links fitted material to its calibration cycles/configuration.

C3 and C4 have separate identified effective parameters. A frequency mismatch is rejected by the solver. Refitting at each frequency is possible; it does not demonstrate a transferable multi-frequency material model.

A held-out mode should lie in an appropriate calibration domain; the calibration maximum |B| is stored for inspection. One held-out run is not a statistical validation campaign.

## Observables and loss

The model's yoke induction is a weighted mean tangential field along the yoke. Compare its AC-centered value to induction inferred from the pickup winding. H on the comparison plots is the same experimental effective `N1*I/ell`, not a claim that the local FEM H is spatially uniform.

Model loss is integrated from the dissipative law over **all modelled steel** (yoke and teeth) and over a period, with sector replication and 2 mm thickness. The experimental loop estimate uses the effective yoke volume. This distinction must be discussed when interpreting loss errors; no empirical correction is applied to force agreement.

Actual experimental quantities and Fourier-smoothed quantities differ slightly. `convergence.csv` compares the model against the fixed Fourier representation at the case time resolution; `examples/measured_30Hz/summary.csv` retains the full-resolution processing values. Do not mix the two silently.

## Refinement and field

Default study: C3 coarse/medium/fine at nt=64, fine at nt=128/256; C4 fine at nt=256. This checks C3 spatial and temporal refinement; C4 needs its own study if separate convergence is required.

Inspect `refinement_changes.csv`, not only the presence of files:

- relative changes of Bm and P between meshes at fixed nt;
- changes with nt at fixed mesh;
- vector-field NRMSE at the same 30 yoke points, at the same t/T=0.5;
- held-out Bm/P errors and time-waveform RMSE;
- periodic histories and sensitivity to calibration/measurement assumptions.

Local probes use the containing triangle's curl(A), which is constant for P1 elements, not the nearest cell centroid. Probe positions deliberately avoid teeth/air boundaries. Pointwise derivatives can converge more slowly than integral quantities.

There is no independently measured local-field map in the supplied data. Therefore local fields are numerical predictions with a numerical refinement comparison. Experimental validation uses pickup-linked induction and loop/loss observables; full local-field experimental validation requires additional measurements.

The checker does not manufacture an acceptance threshold or a “7/7” certificate. Choose and justify numerical/physical tolerances before interpreting results.

## References for software APIs

- [Gridap tutorials](https://gridap.github.io/Tutorials/stable/)
- [Transient nonlinear example](https://gridap.github.io/Tutorials/dev/pages/t018_transient_nonlinear/)
- [GridapGmsh](https://github.com/gridap/GridapGmsh.jl)

These document software APIs, not validation of this particular physical model.

`B_rmse_T` in the convergence table uses uncentered experimental/model waveforms. The `observable_C*.csv` files and plotted curves use identical midpoint AC centering; use those when evaluating pickup-observable RMSE. The difference matters because pickup integration does not determine DC induction.

Current DC is retained, while pickup induction has an unknown constant. This limits interpretation of the effective fit under DC bias; no absolute remanence or DC induction is claimed.
