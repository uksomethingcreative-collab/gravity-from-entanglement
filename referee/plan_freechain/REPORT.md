# Pre-referee report: qnec/kick/freechain/PLAN.md (free-chain large-w approach to R = 1)
23 Dec 2026. I read the plan, estimator/RESULTS.md, step2/common.py, analytic/RESULTS.md, referee/qnec_analytic/REPORT.md and step2/NOTES.md. I ran short checks, saved in this folder: cft_est.py, lat.py, cross.py, chk1.py, lobes.py and their *_output.txt files. The checks use the step2 geometry, v = 1, mix unless stated, and 4 offsets.

## Headline: the checks mostly answer the plan's question already
The current |R-1|(w) on the free chain is mostly not physics. It is made of three separable pieces:

1. **Estimator truncation error, about -4.7/w^2 (th = 0.3) or -5.0/w^2 (th = 0.5).**
   - I fed EXACT CFT data into the step2 estimator: the saturating S = -(1/12) log F', T = -(1/24pi){F,u}, with F the flow map of eps f d/du, sampled at du = 2 per step as the moving cut is.
   - It returns R - 1 = -0.0747, -0.0185, -0.0045, -0.0005 at w = 8, 16, 32, 96. So w^2(R-1) = -4.78 to -4.57 (cft_est_output.txt).
   - Cause: the stride-2 three-point stencil has step h_u = 4 in the packet coordinate, so the error is about (h^2/12) S''''/S''.
   - At th = 0.05 the same control gives -0.0664 / -0.0299 / -0.0165 / -0.0097 at w = 8 / 12 / 16 / 21. The published final-estimator values are -0.0553 / -0.0264 / -0.0167 / -0.0111. **Most of the published free-chain "R - 1" is this artefact.**
2. **A w-independent piece of about +-0.011 that flips sign with the sign of eps.** This is a genuine non-decaying term, and it is the "1/w tail".
   - Cause: the estimator uses dS = S - S_vac, but the QNEC is nonlinear. The full-S expression contains a cross term 12 S_vac' dS'.
   - S_vac' is non-zero because the region [xc, N) ends at the open boundary, with S_vac' ~ 1/L. The geometry scales L with w, so the cross term contributes O(w/L) = O(w^0).
   - The term is lobe-odd. With th >= 0.3 the window holds one inner lobe of T, because T is dominated by the O(eps) term ~ eps f''', which changes sign. Flipping eps selects the mirror lobe, where dS' has the same sign but dS'' has the opposite sign.
   - Evidence (lat_output.txt), th = 0.3, mix, R - 1 at w = 16: -0.0262 (eps = +1), -0.0048 (eps = -1), -0.0261 (eps = +0.25), -0.0039 (eps = -0.25).
     - So R depends on the sign of eps, not its size. Halving the residual difference gives about 0.011 at w = 8, 12, 16, 24 and 32, constant in w.
3. **With the cross term restored and the estimator error removed, a clean C/w^2** (cross_output.txt, mix, th = 0.5).

| w | eps = +1: w^2 (R - 1 - est. err) | eps = -1: same |
|---|---|---|
| 8 | 1.35 | 1.24 |
| 12 | 1.22 | 1.17 |
| 16 | 1.20 | 1.22 |
| 24 | 1.27 | 1.17 |

   - So **R - 1 is about +1.2/w^2 (mix, th = 0.5)**, with no sign-of-eps dependence and no 1/w term.
   - These numbers are preliminary. The estimator correction was subtracted using the CFT profile, which is good to O(w^-4), and the cross term was evaluated with the same stride-2 differences. They are referee checks, not results, and the plan should reproduce them under its own rules.

## 1. Physics expectation
- **C/w^2 is right for the physical part.** The kick does not create charge (particle-hole symmetry at half filling) and has an exponentially small pi component, so there is no dimension-1 operator. Lattice corrections enter as (a/w)^2.
- **Odd terms:**
  - eps/w^3 from nonlinearity times lattice.
  - Position offsets between where S'' and T are evaluated give delta/w, but these cancel at leading order in a threshold window, because T is equal at both edges. That cancellation is the source of the discreteness wiggles.
- **The "genuine 1/w" the plan worried about does exist in the data, but it is w^0, not 1/w, and it comes from the vacuum-subtraction cross term (piece 2 above).** It is a finite-geometry effect, not lattice physics. The plan does not mention it, and fixing it is the main required change.
- **eps dependence.** At fixed eps and large w the state tends to linear response: T1 ~ eps/w^3 is much larger than T2 ~ eps^2/w^4, and the map nonlinearity is eps/w.
  - So there is no eps^2 piece that survives at large w. R is eps-independent at large w.
  - BUT R depends on sgn(eps) through lobe selection unless the cross term is included. The plan's eps = 0.25 / 0.5 / 1 scan would not detect this. Negative eps must be included.
- **Interpretation caveat (important for the write-up).** In the linear-response regime the windowed ratio is sum S1''/sum 2pi T1. The 6S'^2 term is suppressed by eps/w.
  - So at fixed eps and large w the test reduces to a lattice "first law + Bisognano-Wichmann along the null direction" test, not a test of the nonlinear QNEC term.
  - To test the nonlinear term, use a series with eps proportional to w (eps = alpha w, i.e. a fixed-shape conformal map in the scaling limit), or the integrated estimator in section 3.
- **C depends on the geometry, not only on band curvature.** Dispersion accumulates over t0 = 3w + 10 (t/w fixed asymptotically), so it changes the profile at O(t/w^3) = O(1/w^2).
  - C_def is therefore C_def(t/w, th, smoothing kernels), not a pure band-curvature number.
  - The geometry, the threshold and the T kernels must be held fixed in w, as they are now. The +10 in t0 only adds O(w^-3).

## 2. Can C_def be computed analytically?
**A full analytic C_def is not realistic; a partial one is.** The obstacle is on the S side.
- At the leading (linear) order, delta S1 = Tr(delta C_A h_A), with h_A = log((1 - C_A)/C_A) the vacuum single-particle entanglement Hamiltonian of the half-chain. This is the first law, exact for Gaussian states.
- An analytic C needs the long-wavelength (gradient) expansion of the lattice h_A beyond Bisognano-Wichmann. The lattice EH of the hopping chain is known to contain non-BW, longer-range pieces (Eisler and Peschel; Eisler, Tonni and Peschel on the continuum limit). Check the exact papers before citing.
- That expansion is not something to derive in a side step.

**What is analytic.**
- (a) T1 in momentum space, including dispersion over time t.
- (b) A useful identity. Suppose the lattice EH were exactly BW: K_x = 2pi sum_b (b - x)_+ h_b. Then, using energy conservation and the conservation of the total energy current on the free chain (so that d_t j_b = -grad Pi_b defines a local Pi),
  - d_x^2 S1 = 2pi h, d_t d_x S1 = -2pi j_E, d_t^2 S1 = 2pi Pi.
  - So along the cut's direction, (d_t - d_x)^2 S1 = 2pi (h + 2 j_E + Pi). The linear-order null QNEC would then be saturated EXACTLY, for any dispersion, with T_kk^BW = (h + 2 j_E + Pi)/4 (in the code's normalisation).
  - Hence C_def = [BW violation of the lattice EH] + [mismatch between T_def and T_kk^BW] + [smoothing-kernel terms]. The mismatch for e, j and mix is O(1/w^2) and analytic from moments of the dispersion.
  - This decomposition is the realistic route. I have not verified the identity numerically; it is cheap to do.
- **Pitfalls:**
  - Entanglement is nonlinear in the state. This matters only at O(eps/w); the first law handles O(eps).
  - The vacuum cross term (section 0) must be in the bookkeeping.
  - The window picks one lobe, so C is a lobe integral, not a whole-packet one.
  - The T kernels (1/4, 1/2, 1/4 and 1/8, 3/8, 3/8, 1/8 over 2-bond currents) contribute O(1/w^2) definition-dependent terms. Part of the e/j/mix difference is kernel variance, not physics.

**Best substitute.** Exact perturbative-in-eps numerics:
- The first-order delta C is linear in f, and delta S1 comes from h_A via the first law. Combined with an estimator free of truncation error, this gives C to 3 digits from w = 16 to 48.
- The checks above suggest O(w^-4) is already small at w = 16 to 24.

## 3. Estimator B (fixed cut, fine time)
- **Not equivalent at the order that matters.**
  - The moving cut (xc - n, t0 + n) measures (d_t - d_x)^2, i.e. the null derivative.
  - A fixed cut measures d_t^2. These coincide only for exactly chiral S. On the lattice the right mover disperses, so (d_t + d_x) S = O(w^-2) relative, and B differs from the null QNEC at exactly the O(1/w^2) being measured.
  - B can check the exponent but not C_def, so "B preferred if they disagree" is the wrong rule.
- **What B gets right.** S_tt = S_uu for chiral data, and v enters only through u = x - vt. For v = 1 there is no change to the v factor. The (6/c) S'^2 term is invariant under affine rescaling, so the parametrisation is fine.
- **B does not cure the cross-term problem.** S_vac' at a fixed cut is constant and non-zero, so the cross term must be added there too.
- **Better options (recommended instead of B):**
  - (i) Keep the moving cut but take spectral (FFT) derivatives of S(u) on each parity sub-grid (du = 4). Gaussian packets with w >= 8 are well inside Nyquist, so the truncation error is negligible. Then average the two parities.
  - (ii) Or Richardson in stride: (4 R_{d=2} - R_{d=4})/3, which removes the h^2 term.
  - (iii) Keep the "CFT control" (cft_est.py) as a standing test. Any estimator must give |R_CFT - 1| < 10% of the lattice signal at every w.
  - (iv) Optional: an integrated estimator over the whole right-moving packet.
    - The sum of S'' telescopes to zero, and the sum of T equals the conserved right-moving energy E_R, which is analytic.
    - So R_int = [6 sum dS'^2 + 12 sum S_vac' dS'] / (2pi E_R). It is threshold-free and needs only S'.
    - It is an O(eps^2) test that actually exercises the 6S'^2 term. Use it with eps proportional to w or eps >= 1.

## 4. Widths, costs, decision rules
- **th = 0.3 is the worst choice of threshold.** The outer positive lobe of T sits at 0.23 to 0.31 of the maximum (lobes.py: 0.291, 0.306, 0.271, 0.232, 0.253 across w and eps). It switches in and out of the window as w and eps change, which produces discontinuities.
  - Use th = 0.5 as primary, with 0.4 and 0.6 as systematics, or a smooth weight.
- **Widths.** Once fixed, the signal is clean by w = 24. w = 8 to 48 (plus 64 if wanted) is enough; w = 96 (about 4 h for 4 offsets, per sign of eps) is unnecessary. Cost scales as w^4.
- **"Settled" with exact data** needs a systematic error bar, not local slopes.
  - Define sigma(w) = max(offset spread, |th 0.4 - th 0.6|, |spectral - Richardson|, CFT-control residual).
  - Then "settled" means w^2(R-1) is constant within 2 sigma (or within 5%) over the last three widths, and the a/w coefficient in form (iii) is consistent with 0.
  - Local slopes within +-0.1 is a poor criterion when the remaining wiggles are discreteness, not noise.
- **Fit forms.** Use a/w^2 + b/w^3 + c/w^4. Odd powers are allowed through eps/w^3, so fit the eps-even and eps-odd combinations separately. Drop the log form (no basis) or keep it as a curiosity.
- **Agreement with theory.** Only where C_def is actually computed. Otherwise report C_def numerically from the linear-response computation, together with the BW / T_kk^BW decomposition.

## Required changes
1. Include the vacuum cross term 12 S_vac' dS' in the numerator, or equivalently use full S (and full T where relevant). Report R with and without it, so the old "1/w tail" is explained openly.
2. Replace the stride-2 three-point derivatives by spectral or Richardson derivatives, and run the CFT-data control for every estimator at every w.
3. Run both signs of eps (+-0.25, +-1 at w = 16 and 32). Report the eps-even and eps-odd parts. Drop the expectation of a surviving eps^2 piece.
4. Primary threshold 0.5 (systematics 0.4 and 0.6), not 0.3.
5. Do not treat B as the arbiter. It measures d_t^2, not the null derivative, and differs at O(1/w^2). Either drop it or keep it only as an exponent cross-check, with the cross term added.
6. Redefine "settled" with a systematic sigma, as in section 4. Use fit forms with eps-separated parts.
7. State in the write-up that at fixed eps and large w the test is linear-response (first law + BW). The 6S'^2 term enters only at relative eps/w.

## Optional suggestions
- An eps = alpha w series (fixed conformal-map shape) and the integrated estimator R_int, to test the nonlinear term.
- Add the BW-natural definition T_kk^BW = (h + 2 j_E + Pi)/4. Check numerically whether it reduces C. If the lattice EH were exactly BW, C would be 0 at linear order. Compare the lattice h_A with 2pi(b - x) h_b directly; this is a 10-line check.
- Analytic piece: the T_def versus T_kk^BW mismatch from dispersion moments, at fixed t/w.
- Consequence for step 2 (TEBD dR): the -5/w^2 estimator error is common to both chains and cancels at leading order. The cross term also appears in both chains; it cancels at the CFT level (same c and geometry) but not in lattice-specific parts. Check dR with the cross term included before interpreting w-dependence.
