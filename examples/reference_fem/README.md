# Executed reference cases / Các ca đã chạy

These completed cases use the measured example and held-out run 3: C3 coarse/medium/fine at 64 steps, fine at 128 steps. C4 functional verification, when present, is separate at coarse/32 and does not establish C4 mesh/time convergence.

The full default six-case study (including fine/256) is provided as a command in the main README, but was not run to completion for this release. Do not label this reference folder as a completed six-case study.

The first case on each mesh starts at zero; fine/128 uses the preceding solved fine/64 state as an initial guess and solves/checks a new periodic response. No saved result table is substituted for a solve.

Run `julia fem/check.jl --results examples/reference_fem --output results/reference_checks` from the repository root to reproduce the included refinement/probe tables.

VTK files are omitted from this lightweight reference folder; `fem/run.jl` generates them on a new solve. Cell-field CSV and SVG maps are included.
