# Free-chain QNEC: the large-width approach to saturation (plan, for pre-referee; 23 Dec 2026)

## Question
For the kick state on the exact free-fermion chain (v = 1), how does R - 1 approach zero as the packet width w grows, for each lattice definition of T_kk (e, j, mix)? The estimator study (../estimator/RESULTS.md) found |R-1| from .0553 (w = 8) to .0111 (w = 21), with effective exponents drifting down (1.65, 1.54, 1.50) and about 5% wiggles at w >= 16, near the estimator's discreteness floor (about 5e-4). The asymptotic exponent was not settled. A fit a/w + b/w^2 worked to 4.5%; the 1/w piece may be an estimator artefact.

## Expectation (to be checked by the referee before any computing)
1. The chain is exact, so there is no statistical noise: the floor and the wiggles are lattice discreteness in the estimator (integer cut positions, a sample grid locked to the lattice, stride-2 differences, window edges).
2. Physics: the thermal analytic result (../../analytic/RESULTS.md; referee/qnec_analytic/REPORT.md) gives R - 1 = (kappa T^2/3) <x^3>/<x> from band curvature (cos band, kappa = 1/2, with definition-dependent coefficients; zero with the crystal-momentum definition). A packet of width w excites momenta k ~ 1/w, so the analogous expectation is R - 1 = C_def / w^2 + O(w^-4), with C_def computable from the band curvature and the packet's mode occupation, and possibly an eps-dependent (nonlinear-in-kick) piece. A genuine 1/w term would contradict this.

## Method
- Widths: w = 8, 12, 16, 24, 32, 48, 64, and 96 if the cost allows (cost about N^3 x samples; w = 32 takes 52 s per offset, w = 64 about 13 min, w = 96 about 1 h).
- Estimator A (existing): moving cut at the packet speed, final estimator (4 offsets, plain plus pair-averaged), th = 0.3 primary, 0.2 and 0.5 as systematics.
- Estimator B (new, to separate estimator artefacts from physics): fixed cut, fine time sampling (dt = 1/(8v) or finer). For the right-moving packet S depends on x - vt, so d/dt replaces the lattice step of the moving cut, with no sample/lattice aliasing. Requires the left-moving part to be well separated from the cut during the window (check: T and S profiles).
- Kick strength: eps = 0.25, 0.5, 1 at w = 16, 32 (and 64 if cheap), to separate any eps^2 piece; if R - 1 depends on eps, extrapolate eps -> 0 for the exponent.
- Analytic coefficient: compute C_def for the Gaussian kick from the band curvature (small-k expansion of the exact free-fermion expressions), independently of the numerics, before looking at the large-w data.

## Pre-registered analysis
- Fit forms on w >= 16: (i) a w^-p; (ii) a/w^2 + b/w^3; (iii) a/w + b/w^2; (iv) a/w^2 + b log(w)/w^2. Report all; no single preferred form chosen after seeing the data.
- Exponent "settled" if the local slopes between the last three widths agree with each other within +-0.1, for both estimators, at th = 0.3.
- Agreement with theory: (w^2 |R-1|) at the largest widths within 10% of C_def (or a clear trend to it under form (ii)).
- If estimators A and B disagree at large w beyond their discreteness, B is preferred for the exponent (no lattice-locked sampling), and the disagreement is reported.
- No change to these rules after seeing data; any change is recorded openly as a deviation.

## Output
freechain/RESULTS.md with the table, fits, the analytic C_def and a short conclusion, to go into the lattice QNEC note.

## REVISION 1 (23 Dec 2026, after the pre-referee referee/plan_freechain/REPORT.md, BEFORE any free-chain production run)
All seven required changes adopted:
1. Cross term: numerator uses full S minus the vacuum's own expression, L = dS'' + 6 dS'^2 + 12 Sv' dS' (est.py). R is reported with and without it.
2. Derivatives: 5-point stencils on the same-parity sub-grid, with Richardson in stride as the PRIMARY estimator (smallest CFT-control error); plain 5-point as cross-check. The CFT-data control (cft_control.py; exact saturating CFT data through the same estimator) is run at every w and enters sigma. Measured control error, primary, th = 0.5: -6.4e-3, -7.5e-4, -1.8e-4, -3.1e-5, -1.1e-5, -2.8e-6 at w = 8, 12, 16, 24, 32, 48. Requirement: |control| < 10% of the signal at each w used for conclusions (expected to fail at w = 8; w = 8 reported but not used for "settled").
3. Both signs of eps: eps = +-1 at every w; +-0.25 at w = 16 and 32. eps-even and eps-odd parts reported. No surviving eps^2 piece expected.
4. Threshold 0.5 primary; 0.4 and 0.6 systematics.
5. Estimator B dropped.
6. sigma(w) = max(offset spread over 4 offsets, |th 0.4 - th 0.6|/2, |primary - plain 5-point|, |CFT control|). "Settled": w^2 (R-1) constant within 2 sigma or 5% over the last three widths, and the a/w coefficient of a fit a/w + b/w^2 + c/w^3 consistent with zero. Main fit forms: a/w^2 + b/w^3 + c/w^4, separately for eps-even and eps-odd parts.
7. The write-up will state that at fixed eps and large w this is a linear-response (first law + Bisognano-Wichmann) test; the 6 S'^2 term enters only at relative order eps/w.
Widths: 8, 12, 16, 24, 32, 48 (64 optional). Raw series (dS, Sv, Te, Tj per offset) are saved so estimators can be re-applied without recomputing.
Optional items (eps proportional to w, integrated estimator, T_kk^BW definition) deferred until the main result is in.
