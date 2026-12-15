# Verification record — 08.12.2026

This file records executed checks. It is not a laboratory acceptance certificate.

## Experimental processor

Environment: Julia 1.10.10, Linux. Windows was not directly exercised; scripts use portable Julia paths and standard libraries. Follow the same relative-path commands in Git Bash or a terminal, with Julia available on PATH.

| Check | Result |
|---|---|
| Analytical physical identities at 23 and 67 Hz, two amplitudes | Passed |
| Preserve current DC; retain signed loop/pickup relation | Passed |
| MAT writer/reader round trip; C2 V-to-A conversion | Passed |
| Reject missing channels, invalid frequency, unsafe output reuse | Passed |
| Refuse extrapolation and duplicate interpolation abscissae | Passed |
| Unit tests in `test/runtests.jl` | 36 assertions passed |
| Complete synthetic MAT workflow at 20, 40, 60 Hz | 9 runs / 36 MAT processed |
| Synthetic loss versus analytic integral | Maximum relative error 6.17e-7 |
| Independent MAT reader compatibility check | Synthetic MAT opened with its documented fields |
| Parse all generated synthetic SVG | 94 SVG valid; finite coordinates |
| Original measured experiment, five runs at 30 Hz | All 20 MAT read |
| Bm/P versus previously supplied full-resolution reference | Maximum absolute difference below 5e-16 in these numerical columns |
| Independent calibration/held-out identifier guard | Overlap rejected |
| Material refit from included reduced cycles | Reproduced supplied coefficients |

From the full-resolution measured data, piecewise-linear interpolation at 1 T gives C3: 0.7168414838 W and C4: 0.7231059869 W. These are sample-specific results, not expected answers for other measurements.

C4 raw voltage offsets produce integration-drift warnings in several sample runs. These are retained in `quality.csv`; a numerically closed corrected loop does not eliminate calibration uncertainty.

## Physical model

Dependencies: Gridap 0.20.11, GridapGmsh 0.7.4, pinned by `fem/Manifest.toml`.

The shipped verification tables describe fresh solves using the included measured example, with runs 1/2/4/5 for fitting and run 3 held out. The local-field comparison is numerical because independent measured local-field maps are unavailable.

Numerical convergence and physical agreement must be assessed separately. No automatic 7/7 or metrological calibration claim is made. Read `MODEL.md` for constitutive, winding-source, volume and boundary approximations.

Executed C3 cases: coarse/64, medium/64, fine/64 and fine/128. Fine/64 was reproduced after the code cleanup with the same numerical Bm and P. The full default fine/256 study was not run to completion in this release. Commands for that study are provided, but no completed fine/256 result is claimed.

Spatial refinement at nt=64 and the 64-to-128 temporal comparison are included under `examples/reference_fem`; these are refinement evidence, not proof of an asymptotic error bound.

C4 functional case coarse/32 completed from zero with periodic Az residual 9.35e-9 Wb/m. It verifies the C4 data/parameter branch but is not a C4 refinement study. Numerical model-fit errors remain visible in the supplied tables; they were not adjusted to force agreement.
