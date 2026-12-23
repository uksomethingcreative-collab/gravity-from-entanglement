# Referee report: "Lattice tests of the 2D QNEC with kick states" (Claude Docs draft, rev 13, 23 Dec 2026)

Scope: every number and claim in the note was checked against qnec/kick/freechain/ (PLAN.md incl. revision 1, RESULTS.md, analysis_output.txt, cft_control_output.txt, est.py), qnec/kick/step2/ (NOTES.md, reanalysis_output.txt, reanalyse.py, common.py, run_point.py), qnec/kick/tebd_kick.py, qnec/analytic/RESULTS.md and the referee reports plan_freechain, step2_umklapp_prediction and citation_search. Reference abstracts were checked through the arXiv export API. I re-ran three small checks from the saved raw data (no new physics runs). They are described inline below; the scripts were scratch files and are not added to the repository.

## Overall verdict
The note is careful and mostly faithful to the files. The free-chain numbers, the fits, the CFT-control table, the interacting table with its sigma counts, the nulls, v and K all match. The sign reading is now correct. The main problems are: (i) the "linear-response" scope statement is quantitatively misleading, and it undersells what the data actually test; (ii) the description of the time step and the interacting error budget does not match the code; (iii) the kick-mismatch pitfall is given at its old-estimator size; (iv) a few small numerical and consistency errors; (v) one must-cite reference is missing. Fixing these is a few hours of editing. None of them changes the headline result.

## 1. Numbers: what matches
- C values 0.78 / 1.15 / 1.52: these are the eps-even w^2(R-1) values at w = 48 (0.778 / 1.149 / 1.521), and the plateau values agree. OK.
- 1/w coefficients -0.001 +- 0.009 (e), 0.000 +- 0.011 (mix), 0.000 +- 0.015 (j): reproduced by a sigma-weighted fit a/w + b/w^2 + c/w^3 to the eps-even data at w >= 16 (-0.0011 +- 0.0092, -0.0003 +- 0.0112, -0.0001 +- 0.0154). OK. The fit results are not printed in any output file (only in RESULTS.md). analyse.py should print them, so that the note's numbers can be traced to an output file.
- Fit a/w^2 + b/w^3 + c/w^4 (w >= 16, weighted): I get a = 0.746 / 1.124 / 1.492. The note gives 0.75 / 1.13 / 1.49. mix comes out 1.12 from the rounded inputs; this may be rounding, but check it. The fit result also depends noticeably on the weighting (unweighted: 0.71 / 1.05 / 1.39), so say "sigma-weighted".
- CFT-control table (th = 0.5): both columns match cft_control_output.txt exactly ("order 3 rich 0" and "order 5 rich 1"). The "about -5/w^2" check: -0.035 x 144 = -5.0, -0.0021 x 2304 = -4.8. OK.
- Settled criterion and its outcome: as in PLAN revision 1, item 6. OK.
- Kick strength (mix w = 32: 1.087 / 1.100), and eps-odd at most +-0.09 (j: +0.079 / -0.091 at w = 24 / 32) and +-0.003 at w = 48. OK.
- Interacting table: all 12 dR values and sigma counts match reanalysis_output.txt, and so do the budget labels ("complete", "no time-step check", "null and threshold only"). Null: about 1e-5 at w = 8 and at most 1.8e-4 at w = 12. OK.
- v(Delta = -0.5) = 0.650, v(+0.5) = 1.299, K = 3/2 and 3/4: correct for h_b = SxSx + SySy + Delta SzSz. Delta > 0 repulsive with K < 1. OK.
- Geometry: t0 = 3w + 10, nst = 5w + 4, samples 1/v apart, cut moves one site left per sample, u-step 2 per sample (common.geometry, free_series, est.derivs). OK.
- Kernels: e weights (1/4, 1/2, 1/4); j = (1/8, 3/8, 3/8, 1/8) J / v. OK (common.py line 24, tebd_kick.py).
- Pitfall table: the exponent 1.5-1.65 (PLAN), about -5/w^2, about +-0.011 constant in w ("no-cross" column), the 20 sigma (21 sigma in NOTES), 0.002-0.003 at w = 8 (+0.00304 / -0.00246), and eps fit returns v (0.650 / 1.300). These match the files, but see R3 on which estimator they belong to.
- TEBD chain sizes 208-436: correct for the TEBD chains (N = 208, 294, 264, 372, 310, 436). See R5 for the free chain.
- Thermal analytic result (7 pi^2/30) kappa T^2, definition-dependent and zero for crystal momentum: matches qnec/analytic/RESULTS.md and its referee table. OK.

## Required changes

**R1. The linear-response scope statement (Section 7, first bullet) is misleading for the widths used, and it undersells the result.** The asymptotic scaling claim (6S'^2 relative to S'' is O(eps/w)) is right. But the coefficient matters. I recomputed the free-chain R with the 6 dS'^2 term removed (cross term kept), from the saved raw series (mix, th = 0.5, 4 offsets, Richardson):

| w | eps | R-1 full | R-1 without 6 dS'^2 | shift |
|---|---|---|---|---|
| 16 | +1 | +0.0045 | -0.0028 | 0.0073 |
| 16 | +0.25 | +0.0045 | +0.0027 | 0.0017 |
| 32 | +1 | +0.0011 | -0.0024 | 0.0035 |
| 32 | +0.25 | +0.0011 | +0.0002 | 0.0009 |

So the 6S'^2 contribution is about 0.11 eps/w. At eps = 1 it is 2-9e-3 over w = 12-48: larger than R - 1 itself (which is about 1e-3 at w = 32). It is not negligible. Full R, meanwhile, is independent of eps to about 1e-5 (0.25 vs 1). That means the eps^2 part of T_kk balances 6 dS'^2 + dS''^(2) to about 1% of the nonlinear term's size. This is a genuine (if modest) check of the nonlinear structure at second order in the kick. The lattice correction C/w^2 itself, by contrast, is eps-independent, so it arises at linear order. Suggested rewrite: "Asymptotically, at fixed eps, the test reduces to linear response (first law plus Bisognano-Wichmann along the null direction), because the 6S'^2 term is suppressed by about 0.1 eps/w. In the range studied it is not small: at eps = 1 it contributes 2-9e-3 to R, more than R - 1 itself. The eps-independence of R to about 1e-5 shows that it is balanced by the second-order part of T_kk. The lattice correction C is a linear-response effect." Add one line on how this was obtained. Also: in the open chain the 6S'^2 term also enters at linear order, through 12 S'_vac dS'. The +-0.011 sign-flipping artefact shows that this piece is far from negligible.

**R2. The time step is misdescribed (Section 2, Numerics; Section 6 row 4).** The note says "time step 0.2 with 0.1 as a check". In tebd_kick.py, 0.2 (0.1) is used only for the t0 evolution. Between samples the step is dtn = (1/v)/dt_per with dt_per = 4 (8 in the check run): that is 0.385 (0.192) at Delta = -0.5, 0.25 at Delta = 0 and 0.192 at Delta = +0.5. The kick itself takes 20 steps of eps/20. State all three. This also explains why the time-step error is largest at Delta = -0.5 (largest sampling step), which bears on the untested Delta = +0.5, w = 12 point (R6).

**R3. The kick-mismatch pitfall is quoted at its old-estimator size.** "0.002-0.003 in dR at w = 8" and "an apparent 20 sigma effect" are from the old estimator (3-point stencil, no cross term, th = 0.3). I recomputed R_free(eps = v) - R_free(eps = 1) with the corrected estimator (est.py, th = 0.5, offset 0, the same window and vacuum construction as reanalyse.py). Result, e / j / mix: +5.4e-4 / +1.9e-4 / +3.7e-4 (Delta = -0.5, w = 8); -5.0e-4 / -1.0e-4 / -3.1e-4 (+0.5, w = 8); +0.4e-4 / -1.4e-4 / -0.5e-4 (-0.5, w = 12). So with the corrected estimator the mismatch is only a 1-2 sigma effect at w = 8 and negligible at w = 12. Most of the old 0.003 came from the dropped cross term (old R had an eps-odd slope of about 0.011 per unit eps). Say this in Section 6. Otherwise a reader concludes that matching is still essential at the 3e-3 level. Also make the abstract's "once the kick strength is matched" less suggestive, e.g. "with the kick strength matched (which matters at the 1e-4 level with this estimator and the 3e-3 level with the earlier one)".

**R4. The interacting error budget is misstated (Section 3, "Error budget").** The note says sigma for each quantity includes the offset spread and the CFT-control residual, plus null, chi and dt for interacting chains. In reanalyse.py, sigma for dR is max(null, |th0.4 - th0.6|/2, |Richardson - 5pt|, chi256, dt/2). There is no offset term (the TEBD runs use a single offset) and no CFT-control term. Either state that and justify it (both chains use the same offset and the same estimator, so the CFT residual and the offset dependence largely cancel in dR), or add the terms. Also state explicitly that sigma is the largest single systematic, not a quadrature sum, and that there are no statistical errors (exact or deterministic numerics). "n sigma" claims under a max-rule are optimistic when several components are comparable (e.g. Delta = -0.5, w = 12: chi 8.3e-4 and dt 9.9e-4 in e).

**R5. "Chains have 208-436 sites"** (Section 2) is true only for the TEBD chains. The free chains have N = 264 (w = 8) up to 1344 (w = 48). Give both.

**R6. The interacting conclusions need tighter wording.**
- (a) "At w = 8 ... offsets ... do not persist" / "they are gone at w = 12" is true for e (+0.00145 to +0.00008), but not for the dt = 0.2 central value of j at Delta = -0.5 (-0.00113 to -0.00099). They are gone in the half-step run (j +0.00016). They are unresolved at w = 12 because sigma there is about 1e-3. Write: "at w = 12 they are not resolved (sigma about 1e-3, set by the time step), and the half-step run gives e +0.0011, j +0.0002."
- (b) The w = 12, Delta = +0.5 point has neither the chi = 256 nor the dt/2 check. "R agrees with the free chain to within about 1e-3 at w = 12 for both signs" therefore rests, for +0.5, on an assumed time-step error (NOTES: "probably about 1e-3 too"). Say so in the abstract or Section 5.
- (c) "Interactions change R - 1 by at most about 10-20%" uses central values (about 1e-3 against 0.005-0.010). A 2 sigma bound is about 2-3e-3, i.e. up to about 20-60% of the free R - 1 at w = 12. Either say "|dR| of order 1e-3, about 10-20% of the free R - 1" without "at most", or quote a bound with its confidence level.
- (d) Free-chain R - 1 at w = 12 for j is 0.0102-0.0103 (v = 1), and 0.0099 for the matched v = 0.65 reference. "0.011 (j)" should be 0.010. mix is 0.0076 (v = 1) or 0.0074 (v = 0.65). "0.008" is fine for v = 1, but say which reference is meant.

**R7. Internal inconsistency: three vs four pitfalls.** The abstract says "three pitfalls ... dominate"; Section 6 lists four (the fixed time step is the fourth). Make them consistent.

**R8. The "estimator error below 10% of the lattice signal for w >= 12" claim (Section 3) is false for e at w = 12:** 7.5e-4 / 4.9e-3 = 15%. mix is 9.9% and j 7.3%. Since w = 12 is not among the "settled" widths (24 / 32 / 48), the conclusions are unaffected, but the sentence should say "for w >= 16" (e: 1.8e-4 / 2.9e-3 = 6%), or "for w >= 12 except e at w = 12".

**R9. w = 8 is excluded in the free chain but used in the interacting chain.** The free chain says w = 8 is "reported but not used for conclusions" (control error comparable to the signal). The interacting "two widths" rule uses w = 8 and 12. Add one sentence justifying it: the control error is common to both chains and cancels in dR to first order, and the |primary - 5pt| term in sigma (2e-4 at w = 8) covers the residual. Otherwise a referee will flag it as inconsistent.

**R10. Missing must-cite: Kibe and Roy, "Quantum null energy condition in quenched 2d CFTs", arXiv:2503.17448.** The citation search lists it as must-cite: it is the closest recent 2D QNEC work, and it names spin-chain tests as future work. That directly supports the novelty paragraph. Also cite the original QNEC proofs that the introduction implicitly relies on: Bousso, Fisher, Koeller, Leichenauer and Wall, "Proof of the Quantum Null Energy Condition", arXiv:1509.02542 (free bosons), and Koeller and Leichenauer, "Holographic Proof of the Quantum Null Energy Condition", arXiv:1512.06109. The c-dependent 2D strong form also appears in the latter.

**R11. The novelty sentence must state its method.** "A scan of the 497 papers that cite the main QNEC references found no lattice or spin-chain numerical test" should say that it was a title-keyword scan of the INSPIRE citation lists of seven papers, with abstracts read for the hits. It should also say that this is evidence, not proof (e.g. "we are not aware of ..., based on ..."). Note that the earlier keyword search (same report) could not access INSPIRE; only the 22 Dec addendum is the citation-graph scan.

## 2. Physics and framing
- **Sign.** Correct now: the QNEC in the note's form says R <= 1, and R - 1 = +C/w^2 with C > 0 means S'' + 6S'^2 > 2 pi T_kk for these definitions, i.e. the lattice definitions exceed the bound. Consistent in the abstract, Section 4 and Section 7.
- **"Not a violation."** Justified in substance, but the argument should be sharpened (required, R12 below). The relevant facts: (1) the strong form with the (6/c) S'^2 term is a CFT statement (the qnec_analytic referee's point 1: no version exists for non-conformal theories), and the lattice is a CFT only up to irrelevant operators, whose effects are exactly O(a^2/w^2); (2) T_kk has no unique lattice definition; (3) the excess vanishes as w grows. Point (2) is currently supported only by the thermal analogue, where the crystal-momentum definition gives zero. For the kick states no definition with C <= 0 has been shown. Either say that, or compute R for the crystal-momentum (or T_kk^BW) definition on the existing raw series, if they contain the needed correlators. They probably don't (only dS, Te, Tj are saved), in which case just say so. Also, C may receive contributions from the S side (lattice entanglement Hamiltonian beyond BW), not only from T_kk. The abstract's "with these lattice definitions of the null energy the continuum bound is exceeded" puts the whole effect on T_kk. Since e, j and mix all have C > 0, a definition-independent positive part could come from S.

**R12 (required).** Replace "This is not a violation of the QNEC, which is a continuum statement" with the sharper version above. Add that the weak form S'' <= 2 pi T_kk (no S'^2 term), which holds in any QFT, is the one that could be tested without the CFT assumption. Given the 6S'^2 contribution of 2-9e-3 in R1, the weak-form ratio is very likely below 1 at eps = 1 for all w. Report it, since it is one line of code (L = dS'' + 12 S'_vac dS' is not quite the weak form either; define it with the full S'', i.e. including the vacuum S''_vac, and say how the vacuum T is treated).

- **Interacting null.** Mostly well stated ("no interaction effect is resolved at two widths"). See R6 for the wording on w = 8 and on Delta = +0.5. The note does not overclaim a QNEC statement for interacting chains. Good.
- **C's meaning.** The "What C measures" bullet is appropriately modest. Add the S-side point above. Also add that at half filling the cosine band has no quadratic term (eps = sin p), so the first band-curvature correction is cubic and gives (a/w)^2. That is the concrete reason for "dimension-4".

## 3. Formula for R and kick matching versus the code
- R = v Sum(dS'' + 6 dS'^2 + 12 S'_vac dS') / (2 pi Sum T_kk) is exactly est.R_one (cross = True), with derivatives in the null coordinate u (2 sites per sample) on the same-parity sub-grid. The factor v is right: Bisognano-Wichmann gives dS'' = (2 pi / v) h for a chiral packet, and j / v = h for a chiral packet. Richardson is (16 R(h=2) - R(h=4)) / 15 for the 5-point stencil, and the result is the average of plain and pair-averaged series. OK.
- Required (clarity, part of R13): define u (u = x - v t, in lattice units, step 2 per sample), state that primes are d/du, and state ħ = a = 1. As written, "primes are derivatives with respect to the null position" plus the bare factor v leaves the normalisation implicit.
- Kick matching: correctly described. The XXZ kick uses Jxx = f, Jz = Delta f (tebd_kick.py l. 55). The free reference has hopping scaled by lam = v, and its kick generator divides by lam ("unscaled bond", common.py l. 16-17). So the free kick at eps = v equals the XXZ kick's XX part. Window-energy ratios 0.642 / 0.644 / 1.312 against v = 0.650 / 1.299, and eps-matching to 0.1% (step2_umklapp_prediction/REPORT.md). OK. One addition: say that the window is set by the free eps = 1 mix series for both chains (the stored fTe / fTj), as in reanalyse.py.

## 4. References
- [1] BFLW, Quantum Focussing Conjecture: correct for "conjectured".
- [2] Balakrishnan et al.: correct.
- [3] Wall 1701.03196: correct for the 2D strong form and saturation by conformal transformations of the vacuum (consistent with the citation report).
- [4] Malik and Lopez-Mobilia: correct.
- [5] Fliss and Rolph: correct ("new bounds on null energy").
- [6] Kim, Park and Yoo: correct ("entanglement-to-stress relation" in the TFIM, enthalpy density from entropy curvature).
- [7] Leichenauer, Levine and Shahbazi-Moghaddam: the abstract conjectures that "the QNEC is saturated in all interacting theories", referring to the diagonal part of the QNEC; the d > 2 restriction is the paper's setting. Say "the diagonal QNEC". Also say in one clause why it matters here (it motivates the interacting-vs-free comparison), or drop it: in d = 2 there is no diagonal/off-diagonal split, and the 2D QNEC is not generally saturated.
- [8] TeNPy: correct.
- [9, 10] Eisler-Peschel and Eisler-Tonni-Peschel: appropriate for lattice entanglement Hamiltonians beyond BW ([10] most directly).
- [11] Mezei-Virrueta: correct.
- Missing: see R10. Optional: Giudici, Mendes-Santos, Calabrese and Dalmonte, "Entanglement Hamiltonians of lattice models via the Bisognano-Wichmann theorem" (PRB 2018), and Dalmonte, Vermersch and Zoller (Nat. Phys. 2018), on lattice BW corrections, which is exactly what C probes; and Ecker et al. (1901.04499) for numerical QNEC saturation (holographic). Verify IDs before citing.

## 5. Clarity (what a journal referee would ask)
**R13 (required).** Define in the text: u and the derivative normalisation (above); "pair-averaged"; "sub-site offset" (shift of x0 by 0, 1/4, 1/2, 3/4); the Richardson combination; that the window is fixed by the free eps = 1 mix series; and units. The derivative paragraph currently packs four operations into three sentences.

Also:
- **Give the free-chain numbers in a table**, not only in the figure: w, R - 1 for e / j / mix (eps-even), and sigma, with the dominant sigma component. At w = 12 the error bar (0.32 in w^2 units) is dominated by |Richardson - 5pt| = 2.1e-3, which is 43% of the e signal. A reader should see that.
- **Figure**: the caption is a file path. Write a caption: what is plotted (eps-even w^2(R - 1), th = 0.5, Richardson estimator, 4 offsets), what the bars are (largest systematic, not 1 sigma statistical), and why w = 8 is omitted. Consider adding the fitted a/w^2 + b/w^3 + c/w^4 curves.
- The abstract's first sentence is long and states the result twice (once before the setup). Lead with the setup, then the result.
- The CFT-control column header "Earlier three-point estimator" is the 3-point stencil at th = 0.5, not the full earlier pipeline (which used th = 0.3). Say so.
- Section 1: "Both turn out to matter at the 10^-3 to 10^-2 level": say "in R".
- Section 6 last paragraph (BLAS threads): a computing anecdote. Move it to the repository notes or a footnote.
- The pre-registration language ("rule fixed before the runs") is good. Add one sentence listing the deviations (matched reference; re-analysis with the corrected estimator), since these were recorded as deviations in NOTES.md.

## Optional suggestions
- O1. Print the fit results (both forms, weighted, with errors) from analyse.py into analysis_output.txt, so every number in Section 4 has a file source.
- O2. If any compute is spent, the most informative cheap addition is a free-chain series with eps proportional to w (or eps = 0.25, 0.5, 1, 2 at w = 32) to quantify the nonlinear balance found in R1. It is exact and fast, and turns R1 into a stated result ("the second-order QNEC structure holds on the lattice to X% at w = 32").
- O3. Report the T_kk^BW = (h + 2 j_E + Pi)/4 definition suggested by the plan referee, if the needed correlators can be added to free_series cheaply. The plan referee argues it saturates the linear-order null QNEC exactly, so it would isolate the S-side (non-BW) part of C. That addresses the "not a violation" argument (R12) directly.
- O4. Quote C with an uncertainty, e.g. C_e = 0.78 +- 0.02 (from the w = 48 sigma), and note that the 1/w^2 + 1/w^3 + 1/w^4 fit gives values about 4% lower (0.75 / 1.12 / 1.49), so the "few per cent" uncertainty includes the fit-form choice.
- O5. Since the time step dominates at w = 12, a w = 16 run should use per-sample steps of at most 0.1 at every Delta. The NOTES lesson ("budget for dt/2 at every width") belongs in the limitations bullet.
- O6. Authorship line: fine. Consider "numerical calculations and drafting by Claude (Anthropic); independent checks by separate AI referee instances" for clarity.
- O7. The repository link is public and contains the cited folders (checked 23 Dec 2026). Pin a commit hash or tag in the note so the numbers stay reproducible after later edits.
