# Estimator fix on the exact free chain (referee step 1, scan/SUMMARY.md)
Free fermions in the scan geometry (v = 1), unit-step width grid. Goal: a smooth, monotone |R-1|(w).

| estimator | behaviour on the unit-step grid (study*.py) |
|---|---|
| median over core (the scan's) | odd/even sawtooth; local p from -1.0 to +4.6 (referee) |
| integrated over the core | still non-monotone |
| integrated over the whole window (T > 0.05 Tmax), averaged over 4-8 sub-site offsets | much smoother; offset spread about 0.001; residual odd/even pattern |
| ... also averaged over lattice parity or time parity | no change, so neither is the cause |
| ... with pair-averaged samples alone | odd/even pattern flips phase, so it is aliasing between the sample grid and w |
| **final: mean over 4 offsets of 1/2 [R_int(samples) + R_int(pair-averaged)]** | **smooth** |

**Final estimator, |R-1| (final_output.txt):**

| w | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| \|R-1\| | .0553 | .0439 | .0365 | .0308 | .0264 | .0230 | .0203 | .0182 | .0167 | .0152 | .0140 | .0126 | .0119 | .0111 |

- Local p: 1.96 1.74 1.78 1.78 1.75 1.63 1.65 1.28 1.62 1.42 1.87 1.11 1.40. Smooth to about w = 15; at w >= 16 there are about 5% wiggles as |R-1| approaches the noise level (about 5e-4).
- Fits: p = 1.65 (w >= 8), 1.54 (w >= 12), 1.50 (w >= 16). The effective exponent drifts down. A 0.092/w + 2.75/w^2 form fits to within 4.5%; a 1/w^2 + 1/w^3 form fits only to 12%.
- The asymptotic exponent is NOT settled. The data look like a slow 1/w tail plus a 1/w^2 piece, but that is not established; the 1/w piece could be an estimator artefact (a fixed lattice step relative to w).

**Plan for step 2 (to be pre-checked).** Measure dR(w) = R_TEBD(Delta, w) - R_free(v(Delta), w) using the same geometry, the same kick offset and this estimator, so that offset and estimator effects largely cancel in the difference. Then only one TEBD run is needed per point.

**SUPERSEDED (23 Dec 2026):** the |R-1| values and exponents above are dominated by two estimator artefacts (a -5/w^2 truncation error and a dropped vacuum cross term). See ../freechain/RESULTS.md: with a corrected estimator R - 1 = C/w^2 with C ≈ 0.78 (e), 1.15 (mix), 1.52 (j) and no 1/w term.
