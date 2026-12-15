# Numerical method / Phương pháp tính

All quantities are converted to SI before integration. The frequency is an explicit input, supplied from the actual experiment; it is not estimated by this release.

## Geometry approximation

For the sample yoke:

- `S = (Do - Db) * h / 2`, with lengths in metres;
- `ell = pi * (Do + Db) / 2`;
- `Vy = S * ell`.

Do = 0.490 m, Db = 0.4015 m, h = 0.002 m give S = 8.85e-5 m² and ell ≈ 1.400365 m. The 0.330 m bore is not the yoke inner diameter. Effective section, stacking factor and uncertainty must be assessed for another sample; the supplied calculation uses the geometric steel thickness without an extra packing-factor correction.

## Window, integration and signs

A central nominal period T = 1/f is selected. Both boundaries are linearly interpolated from the actual time array. Fewer than 16 intervals per period are rejected; that minimum is a guard, not a guarantee of adequate bandwidth. Choose a sufficient sampling rate for the harmonics of interest. C1–C4 must have identical time arrays.

`H(t) = N1 * I(t) / ell`.

For C3 and C4 separately, remove the time-weighted voltage mean over the selected period, then use the trapezoidal rule:

`q[k+1] = q[k] - (u[k+1] + u[k]) * (t[k+1] - t[k]) / 2`.

`B = q / (Nj*S)`; subtract the midpoint `(max(B)+min(B))/2`.

The negative sign follows the chosen Faraday voltage convention. The actual probe/winding polarities must be recorded and checked. Current DC is retained. The unknown integration constant means that absolute DC induction and remanence cannot be independently recovered by this procedure.

`Bm = (max(B)-min(B))/2`; `Ha = (max(H)-min(H))/2`.

## Loss estimates

`Ploop_signed = f * Vy * integral(H dB)`;

`Ploop = abs(Ploop_signed)`.

`Ppickup_signed = (N1/Nj) * mean(I * (uj - mean(uj)))`.

For the stated Faraday convention, `Ploop_signed ≈ -Ppickup_signed`; small discrete differences remain because trapezoidal integration of a product is not an exact discrete product rule. Compare signs before using a magnitude. Agreement of these two estimates is partly algebraic and is not an independent calibration test.

`Pin = mean(u1*I)`; `Pcu = Rwinding*mean(I^2)`; `Pbalance = Pin-Pcu`.

C1 must measure the winding itself if this balance is used. Copper resistance changes with temperature. Probe phase errors, incomplete flux linkage, effective volume assumptions and other power paths can cause disagreement. Vrms*Irms alone is not the active power.

## Quality outputs

`B_raw_drift_T` retains the integral drift before voltage-offset correction; `q_closure_Vs` is the residual after correction. The latter is made nearly zero by construction and is not a stationarity test.

`quality.csv` compares complete consecutive periods of the record using the same processing rule. Relative span is `(max-min)/mean(abs(values))`; with fewer than two periods it is unavailable (`NaN`). A 5% warning is a diagnostic hint, not a normative acceptance limit. Check raw waveforms for transients, clipping and distorted/noisy signals; the code cannot reliably infer device clipping limits without instrument metadata.

Full and one-period plots are separate. Min/max envelopes reduce displayed points only; numerical integration uses full-resolution data.

## Interpolation and multiple frequencies

Each P(Bm) or P(Ha) point represents one measured operating mode. Lines connect measured points and do not imply a fitted material law.

For target B*, sort measured `(Bm,P)` pairs and use the two adjacent points:

`P(B*) = Plo + (B* - Blo)/(Bhi - Blo) * (Phi - Plo)`.

No extrapolation. Duplicate B values require an explicit repeated-measurement policy. Uncertainty/confidence intervals are not automatically estimated.

Compare frequencies at a common Bm inside the measured range of each frequency. For sinusoidal flux only, U2,rms ≈ 4.44*f*Nj*S*Bm; this relation explains why constant voltage does not fix Bm across f. Processing itself uses time-domain integration and does not assume sinusoidal flux.
