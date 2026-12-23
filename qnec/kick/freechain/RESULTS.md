# Free-chain QNEC: approach to saturation at large width (23 Dec 2026)
Plan: PLAN.md (revision 1, after the pre-referee referee/plan_freechain/REPORT.md, before any production run). Code: est.py, run_free.py, analyse.py, cft_control.py. Output: analysis_output.txt, cft_control_output.txt. Raw series: raw_w*_eps*.npz, svac_w*.npz.

## Result
For the kick state on the exact free-fermion chain (v = 1), R - 1 = C_def / w^2 with no 1/w term, independent of the kick strength and its sign:

| definition | w^2 (R-1) at w = 24 / 32 / 48 | fit a/w^2 + b/w^3 + c/w^4 (w >= 16): a | a/w coefficient (fit a/w + b/w^2 + c/w^3) | settled (pre-registered rule) |
|---|---|---|---|---|
| e | 0.789 / 0.782 / 0.778 (w^2 sigma 0.09 / 0.05 / 0.02) | 0.75 | -0.001 +- 0.009 | yes |
| j | 1.544 / 1.511 / 1.521 (0.12 / 0.12 / 0.09) | 1.49 | -0.000 +- 0.015 | yes |
| mix | 1.166 / 1.147 / 1.149 (0.09 / 0.07 / 0.05) | 1.13 | -0.000 +- 0.011 | yes |

So C_e ≈ 0.78, C_mix ≈ 1.15, C_j ≈ 1.52, with uncertainties of a few per cent. Values are eps-even parts at th = 0.5, primary estimator (5-point + Richardson, cross term included).
- Kick strength: eps = 0.25 and 1 agree within sigma at w = 16 and 32 (e.g. mix w = 32: 1.087 / 1.100 for +0.25 / +1).
- eps-odd parts: at most +-0.09 in w^2 units (j at w = 24-32, a window-edge effect), +-0.003 at w = 48; consistent with zero within sigma.
- The approach to saturation is the expected lattice (dimension-4) correction, definition-dependent by a factor of 2 between e and j. C > 0 means R > 1: since the QNEC says R <= 1, these lattice definitions EXCEED the continuum bound by C/w^2 (corrected 23 Dec 2026; an earlier line here said the opposite). As with the chiral thermal state (../../analytic/), this is a definition-dependent lattice correction, not a QNEC violation: T_kk has no unique lattice definition and the excess vanishes as w grows.

## What the old numbers were (estimator/RESULTS.md, step2)
- The old estimator (3-point stencil, stride 2, no cross term, th = 0.3) gave R - 1 of -0.016 to -0.019 at w = 24-48 (eps = +1) and +0.003 to +0.008 (eps = -1). Two artefacts, both found by the pre-referee and confirmed here:
  1. A truncation error of about -5/w^2 from the coarse stencil: exact CFT data (R = 1) through the old estimator gives -0.08 (w = 8), -0.02 (w = 16), -0.005 (w = 32).
  2. A non-decaying term of about +-0.011 that flips with the sign of eps: the QNEC is nonlinear in S, and subtracting the vacuum entropy first drops a cross term 12 S_vac' dS'. S_vac' is non-zero because the region ends at the open boundary at a distance that scales with w. ("no-cross R-1" column in analysis_output.txt: about +-0.010 to 0.011 at every w.)
- The earlier "effective exponent 1.5-1.65" and the "1/w tail" were these artefacts. Withdrawn.

## Caveats and scope
- At fixed eps and large w this is a linear-response test (first law plus Bisognano-Wichmann along the null direction); the 6 S'^2 term enters only at relative order eps/w. A test of the nonlinear term needs eps growing with w or the integrated estimator (optional items in the plan, not done).
- C_def depends on the fixed geometry (t0/w), the threshold and the T smoothing kernels, not only on the band curvature; it is a property of this protocol. No analytic value has been computed (the pre-referee explains why a full one is not realistic).
- w = 8 fails the CFT-control requirement (control error 6e-3, comparable to the signal) and is not used for conclusions.

## Consequence for step 2 (TEBD dR)
The -5/w^2 estimator error is common to both chains and largely cancels in dR, but the cross term depends on each chain's own vacuum entropy profile and need not cancel. Step 2 should be re-analysed with this estimator; that needs the XXZ vacuum S along the cut (one DMRG per Delta and width; the raw TEBD series are saved).

## Extras for the note (extras.py, extras_output.txt; referee/note_draft1/REPORT.md R1, R12)
- Size of the nonlinear term: removing 6 dS'^2 (cross term kept) shifts R by 0.0067 (w 16), 0.0045 (24), 0.0033 (32), 0.0022 (48) at eps = +1 and by 0.0016 / 0.0008 at eps = 0.25 (w 16 / 32): about 0.11 eps / w, larger than R - 1 itself. Full R is eps-independent to 1e-5 - 8e-5 (mix, eps 0.25 vs 1), so the second-order part of T_kk balances the nonlinear entropy term to about 1.5% (w 16) and 0.4% (w 32). C itself is eps-independent, so it arises at linear order.
- Weak form: R_weak = v sum dS'' / (2 pi sum T) is not a bound (it flips sign with eps, about +-0.01: the open-boundary cross term is absent from it). With the full S'' it is dominated by the vacuum curvature S''_vac from the open boundary. So the weak form is not cleanly testable in this geometry; no claim is made.
