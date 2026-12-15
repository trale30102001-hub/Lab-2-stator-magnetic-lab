# Examples / Ví dụ

## Synthetic demo

Run `julia scripts/demo.jl --output results/demo`. All MAT files it creates are synthetic and clearly named `SYNTHETIC_...`. No laboratory data or fitted steel parameters are claimed. Exact loss values are written to `synthetic_exact.csv`; interpolation at 1 T is piecewise-linear between the generated levels, not the analytic quadratic value.

## Measured 30 Hz example

This separate example permits a complete Gridap run without downloading large MAT files. It does not limit the main processor to 30 Hz.

Source: the user's previously supplied AKIP recordings, five modes × four channels. All twenty original MAT files were read by the new Julia processor. `input_inventory.csv` stores their SHA-256 values and original units; C2 is already A. Original MAT files are not included in this lightweight repository.

Each `cycle_run_*.csv` contains 4097 uniformly selected rows (including endpoints) from the full-resolution processed cycle. No noise reduction is applied to these stored rows. The model then applies its explicitly documented Fourier representation. `cycle_reduction.csv` records the full cycle size and SHA-256 before reduction.

`summary.csv` and `quality.csv` are computed from the **original full-resolution MAT**, not recomputed from the reduced CSV. Rerunning on the original MAT is the route to full experimental reproducibility. The reduced cycles are a runnable educational model input, not substitutes for raw data.

Calibration uses modes 1, 2, 4, 5; mode 3 is held out. The supplied `fit/material.toml` is reproducible with `fem/fit.jl`; the README uses a fresh fit in `results/` so students can follow the full workflow.

The supplied geometry and winding conversion are assumptions for this sample. Their use does not certify traceable amplitude/phase calibration. In particular, raw C4 voltage offsets produce visible integration-drift warnings; do not hide them.

## Executed Gridap outputs

`reference_fem/` contains completed representative cases and refinement tables. Read its README for the exact coverage; it is not the full default six-case study.
