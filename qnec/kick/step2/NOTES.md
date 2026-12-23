# Step 2 notes (pre-registered plan: referee/plan_step2/REPORT.md)
## Null check, Delta = 0, w = 8, chi = 128 (run_point.py; raw saved)
dR e / j / mix = -0.0019 / +0.0012 / -0.0004 at th = 0.05. FAILS the pre-registered |dR| <= 5e-4 for e and j.
Second referee (via Josh, 21 Dec): 'mix passes' must NOT count, since it is two failing numbers cancelling. Adopted: no mix-only fallback.
Tail-trim diagnosis (from saved raw data):

| th | 0.02 | 0.05 | 0.1 | 0.2 | 0.3 | 0.5 | 0.7 |
|---|---|---|---|---|---|---|---|
| dR e | -0.0020 | -0.0019 | -0.0014 | -0.0011 | +0.0001 | +0.0001 | -0.0003 |
| dR j | +0.0015 | +0.0012 | +0.0011 | +0.0006 | -0.0001 | -0.0001 | -0.0002 |

- The largest single TEBD energy error (about 0.7% of Tmax) sits at the end of the sweep, where T is about 0. So the error lives in the tails, and with th >= 0.3 all three definitions pass.
- This is a trade-off in the estimator: a wide window smooths sampling aliasing but imports tail errors.

**Free-chain smoothness at th = 0.3**, single offset (smooth_th03.txt): |R-1| = .0677 .0586 .0490 .0421 .0363 .0339 .0307 .0290 .0249 for w = 8-16.
- Smooth up to w = 12; wiggles of about +-0.004 at w = 12-16.
- Acceptable for dR, because geometry and offset are matched, so the wiggles cancel in the difference.

**Plan**
- Primary window th = 0.3 (0.2 and 0.5 as systematics).
- Null checks at chi = 96 / 128 / 192 for a convergence trend.
- Proceed to Delta != 0 only if all three definitions pass at th = 0.3 and the error shrinks with chi.

## Null-check accuracy trend (null_trend.txt): dR e / j / mix by window threshold
| chi | th 0.05 | th 0.3 | max \|dTe\|/Tmax |
|---|---|---|---|
| 96 | -0.0007 / +0.0001 / -0.0003 | +0.0002 / -0.0003 / -0.0001 | 2.1e-3 |
| 128 | -0.0019 / +0.0012 / -0.0004 | +0.0001 / -0.0001 / -0.0000 | 6.7e-3 |
| 192 | +0.00007 / -0.00002 / +0.00003 | +0.00004 / +0.00002 / +0.00003 | 2.5e-4 |

- The error is not monotone between chi = 96 and 128 (chi = 128 had the larger tail error), so a single rerun would have been misleading.
- At chi = 192 every definition passes at every threshold with |dR| <= 7e-5, and the worst tail energy error drops 27x.
- Decision: step 2 uses chi >= 192. The Delta = +0.5, chi = 128 point is NOT trusted and is rerun at chi = 192 (with Delta = -0.5).

## Delta = -0.5, w = 8, chi = 192 (first interacting point that passes the null standard)
dR e / j / mix by threshold:

| th | dR e / j / mix |
|---|---|
| 0.05 | +0.0037 / +0.0014 / +0.0026 |
| 0.2 | +0.0041 / +0.0013 / +0.0027 |
| 0.3 | +0.0038 / +0.0010 / +0.0024 |
| 0.5 | +0.0036 / +0.0009 / +0.0023 |

- dR(mix) is about +0.0024 and stable across thresholds; the null at the same chi is about 5e-5.
- NOT yet resolved: the pre-registered sigma also needs a dt/2 check (now running, tebd_dt = 0.1 with 8 sub-steps per sample) and a chi = 256 check at Delta != 0.

## Delta = +0.5, w = 8, chi = 192
dR e / j / mix by threshold:

| th | dR e / j / mix |
|---|---|
| 0.05 | -0.0016 / -0.0013 / -0.0014 |
| 0.2 | -0.0021 / -0.0024 / -0.0023 |
| 0.3 | -0.0022 / -0.0013 / -0.0018 |
| 0.5 | -0.0027 / -0.0025 / -0.0026 |

- Sign opposite to Delta = -0.5 (+0.0024).
- Threshold spread is about 0.001 (larger than at Delta = -0.5).
- Still pending: the dt/2 and chi = 256 checks. The dt/2 run at Delta = -0.5 was lost in a workspace restart and has been restarted.

## Delta = -0.5, w = 8: error budget complete (sigma.py; sigma_m05_w8.txt)
chi = 256 (6097 s) and dt/2 (tebd_dt = 0.1, 8 sub-steps per sample; 6959 s) both done. sigma = max(null, chi, dt) per definition.

| th | e: dR, sigma, ratio | j: dR, sigma, ratio | mix: dR, sigma, ratio |
|---|---|---|---|
| 0.2 | +0.00412, 0.00012, 35 | +0.00132, 0.00072, 1.8 | +0.00273, 0.00034, 8 |
| **0.3 (primary)** | **+0.00384, 0.00019, 20** | **+0.00101, 0.00004, 27** | **+0.00244, 0.00012, 21** |
| 0.5 | +0.00357, 0.00025, 14 | +0.00090, 0.00022, 4 | +0.00225, 0.00023, 10 |

- At the primary window, all three definitions exceed 3 sigma by a wide margin, with the same sign. This is the first width for the "resolved" rule; it needs a second width (w = 12, running).
- Caveat: j at th = 0.2 is only 1.8 sigma, because the dt/2 run shifts j there by 7e-4 (2e-5 at th = 0.3). The wider window reaches samples where j is time-step sensitive. Reported as is.
- The definitions agree in sign but not in size: dR(e) is about 4x dR(j). The interaction correction is definition-dependent at this width, as the free-chain correction was.

## Delta = -0.5, w = 12 (chi 192, 7322 s) and a prediction recorded BEFORE further data
Primary window (th = 0.3), dR e/j/mix: +0.00059 / -0.00009 / +0.00025 (w = 8: +0.00384 / +0.00101 / +0.00244). No error budget yet: the w = 12 null and chi/dt checks are missing (sigma_m05_w12_partial.txt). Not "resolved" or "unresolved" yet under the pre-registered rule.

Hypothesis, written down at 17:25 on 22 Dec 2026, before the w = 12 null, Delta = +0.5 at w = 12 or any further run:
dR is a lattice (irrelevant-operator) correction, not an interacting violation or modification of the QNEC. If the leading correction is the umklapp operator of dimension 4K, dR ~ w^-(4K-2): Delta = -0.5 (K = 3/2) gives w^-4, a factor of 0.20 from w = 8 to 12 (observed: e 0.15, mix 0.10); Delta = +0.5 (K = 3/4) gives w^-1, a factor of 0.67.
Prediction: |dR(+0.5, w=12)| / |dR(+0.5, w=8)| at th = 0.3 is well above the -0.5 ratio, roughly 0.5-0.8 in mix. If it is about 0.1-0.2 like -0.5, the umklapp story is wrong (a w^-2 T Tbar-type correction common to all Delta would be the next candidate).
No exponents will be quoted from two widths (pre-registered rule).

## CORRECTION (22 Dec 2026, ~17:45): the free reference was kicked at the wrong strength
Found by the referee (referee/step2_umklapp_prediction/REPORT.md) and checked here (amp2.py, decomp.py): the TEBD kick uses the full XXZ bond, which injects v(Delta) times the energy of the free reference's kick (common.py kicks the free chain with the unscaled bond, A = H f / lam). Window-energy ratios TEBD/free: 0.642 (-0.5, w=8), 0.644 (-0.5, w=12), 1.312 (+0.5, w=8); the free chain kicked at eps = v reproduces them, and a fit for eps gives 0.650 and 1.300 = v. The null (Delta = 0, v = 1) could not catch this. My earlier note ("eps = 1 in both chains") was wrong.

Because R depends on kick strength at order eps^2, most of the pre-registered dR is this mismatch, not interactions: R_free(eps=v) - R_free(1) in mix at th = 0.3 is +0.00304 (-0.5, w8), +0.00122 (-0.5, w12), -0.00246 (+0.5, w8), against dR(mix) = +0.00244, +0.00025, -0.00175.

Withdrawn: the reading of the Delta = -0.5, w = 8 "resolved at 20 sigma" result as an interaction effect, and the umklapp hypothesis/prediction recorded above (first-order umklapp also vanishes in the bulk, per the referee; the steep fall at -0.5 was a decaying mismatch term partly cancelling a negative remainder).

Decision, recorded openly as a deviation from the pre-registered plan: the pre-registered dR (eps = 1 reference) is kept and reported, because it was pre-registered, but it is confounded. The primary quantity from now on is dR_m = R_TEBD - R_free(eps = v), same windows, same error-budget rules (sigma_matched.py). Confirmed by Josh, 22 Dec 2026 17:33.

Matched results so far, th = 0.3, dR_m e / j / mix:
- -0.5, w=8 (full budget): +0.00060 (3.1 sigma) / -0.00183 (49 sigma) / -0.00061 (5.3 sigma)
- +0.5, w=8 (null only so far): +0.00037 / +0.00105 / +0.00070
- -0.5, w=12 (no budget yet): -0.00066 / -0.00129 / -0.00098
The residual flips sign with Delta, the definitions disagree with each other (e vs j at -0.5, w=8), and it does not clearly fall from w = 8 to 12. Nothing is claimed from it yet.

Recorded before the Delta = +0.5, w = 12 run (referee's numbers): the mismatch alone predicts pre-registered dR(+0.5, w=12) of mix -0.00103, e -0.00109, j -0.00097 if dR_m were zero. Umklapp test, if attempted, goes on dR_m and needs a third width (w = 16): over 8 -> 16, w^-1 gives 0.50, w^-2 gives 0.25.

## Matched results at w = 8 across windows (sigma_matched_*.txt; +0.5 chi256 done, 11884 s; +0.5 dt/2 not run)
dR_m e / j / mix at th = 0.2 / 0.3 / 0.5:
- -0.5: e +0.0016 / +0.0006 / +0.0001; j -0.0010 / -0.0018 / -0.0023; mix +0.0003 / -0.0006 / -0.0011
- +0.5: e +0.0000 / +0.0004 / +0.0003; j -0.0004 / +0.0011 / +0.0001; mix -0.0002 / +0.0007 / +0.0002
Reading: the spread across windows is larger than the pre-registered sigma (which has no window term), so the matched residual at w = 8 is dominated by estimator/window systematics. The only window-stable signal is j at Delta = -0.5 (negative in all three windows, -0.001 to -0.002). Nothing at Delta = +0.5 is stable in sign. Per the plan, the window spread is reported as a systematic; no "resolved" claim for the matched quantity at w = 8 except, at most, j at -0.5, and that needs w = 12 confirmation.
Running: Delta = 0, w = 12 null; Delta = +0.5, w = 12 (chi 192).

## Delta = 0, w = 12 null (10756 s) and matched Delta = -0.5, w = 12
Null passes: |dR(Delta=0, w=12)| <= 2.3e-4 at all windows and definitions (pre-registered limit 5e-4); larger than at w = 8 (<= 7e-5), about 1.5e-4 in e and j at th = 0.3.
Matched dR_m(-0.5, w=12), e / j / mix at th = 0.2 / 0.3 / 0.5 (null-only sigma; chi256 running, dt/2 not run):
e -0.0005 / -0.0007 / -0.0002; j -0.0009 / -0.0013 / -0.0013; mix -0.0007 / -0.0010 / -0.0008.
At w = 12 the sign is negative in every definition and window, unlike w = 8.
j at Delta = -0.5 is the one window-stable quantity at both widths (w = 8: -0.0010 / -0.0018 / -0.0023; w = 12: -0.0009 / -0.0013 / -0.0013). If the w = 12 chi256 check holds, it meets the pre-registered "> 3 sigma at >= 2 widths" rule (th = 0.3: 49 sigma at w = 8, 7 sigma at w = 12 null-only).
Interpretation (not a claim): R still tends to 1 in both chains; this would say the interacting chain approaches 1 slightly differently from the free chain at these widths (order 1e-3, sign depending on Delta), i.e. a finite-width correction that depends on the interaction. Not a QNEC violation, and no rate is quoted from two widths.

## Delta = +0.5, w = 12 (chi 192, 14376 s): recorded prediction checked
Pre-registered dR(+0.5, w=12) at th = 0.3, e / j / mix: -0.00125 / -0.00063 / -0.00094. The mismatch-only prediction recorded before the run: -0.00109 / -0.00097 / -0.00103. Mix agrees to 1e-4: the pre-registered dR at +0.5 is the kick-strength mismatch, as predicted.
Matched dR_m(+0.5, w=12), e / j / mix at th = 0.2 / 0.3 / 0.5: e -0.0002 / -0.0002 / +0.0000; j -0.0004 / +0.0004 / +0.0004; mix -0.0003 / +0.0001 / +0.0002. Consistent with zero within the window spread (and e within the null). No interaction effect at Delta = +0.5 at either width.
Status: the only surviving candidate is Delta = -0.5 (negative at w = 12 in every window; j about -0.001 at both widths), pending the w = 12 chi256 run.

## Delta = -0.5, w = 12, chi 256 (12697 s): the j candidate survives the bond-dimension check
Matched dR_m(-0.5, w=12) with null + chi sigma (dt/2 running): j -0.00092 (1.7 sigma) / -0.00129 (7.1 sigma) / -0.00126 (17.6 sigma) at th = 0.2 / 0.3 / 0.5; e -0.00047 / -0.00066 / -0.00024 (1.1 / 2.1 / 0.4 sigma); mix -0.00070 / -0.00098 / -0.00075 (10 / 7.4 / 2.4 sigma).
At the primary window j is > 3 sigma at both widths (w = 8: 49 sigma with the full budget; w = 12: 7.1 sigma, dt/2 pending). If dt/2 does not change it, j at Delta = -0.5 meets the pre-registered "resolved" rule for the matched quantity. e does not resolve at w = 12. No exponent quoted (two widths only).

## STEP 2 VERDICT (23 Dec 2026, 09:30): no interaction effect resolved at two widths
Delta = -0.5, w = 12, dt/2 (tebd_dt = 0.1, 8 sub-steps; 16604 s, checkpointed; restarted once from scratch before its first checkpoint). Full matched budget (sigma_matched_-0.5_12.txt), th = 0.3: e -0.00066 (0.6 sigma), j -0.00129 (1.1 sigma), mix -0.00098 (0.9 sigma). The dt/2 shift (about 0.0011) is as large as the signal.
dR_m in the dt/2 run itself, th = 0.2 / 0.3 / 0.5: e +0.0002 / +0.0004 / +0.0005; j -0.0007 / -0.0002 / -0.0004; mix -0.0003 / +0.0001 / +0.0001. The w = 12 "negative in every window" result came mostly from time-step error in the dt = 0.2 run. At w = 8 the dt/2 run agrees with dt = 0.2 (j -0.0018 at th = 0.3 in both).

Verdict under the pre-registered rule (matched reference, as confirmed by Josh):
- Not resolved. j at Delta = -0.5 is > 3 sigma at w = 8 only; at w = 12 it is 1.1 sigma. No quantity at either Delta passes "> 3 sigma at >= 2 widths". No exponent is quoted.
- What can be said: with the kick strength matched, R in the interacting XXZ chain agrees with the free chain to within about 1e-3 at w = 12 for Delta = +-0.5 (time-step limited). At w = 8 there is a resolved j-definition offset of about -0.002 at Delta = -0.5, which is much smaller at w = 12 in the more accurate run; consistent with a finite-width correction, not established as one.
- The pre-registered (unmatched) dR is reported as recorded; it is dominated by the kick-strength mismatch (CORRECTION section above).
- Caveats: the w = 12 points at Delta = 0 and +0.5 have no dt/2 check; given the -0.5 result, their time-step uncertainty is probably about 1e-3 too.
- Lessons for any follow-up: match the kick strength (eps = v) from the start; budget for dt/2 at every width (it mattered at w = 12, not at w = 8); checkpointing is in place.

## DEVIATION, recorded before computing (23 Dec 2026, 12:15): re-analysis of step 2 with the corrected estimator
The free-chain study (../freechain/RESULTS.md, pre-refereed) showed the step-2 estimator has a -5/w^2 truncation error and drops the vacuum cross term 12 Sv' dS'. The truncation error is common to both chains and should largely cancel in dR; the cross term depends on each chain's own vacuum entropy profile and need not. All saved TEBD runs are re-analysed (no new TEBD) with:
- estimator: ../freechain/est.py (5-point + Richardson, cross term, th = 0.5 primary, 0.4 / 0.6 systematics), applied identically to the TEBD series and to the matched free reference (eps = v);
- vacuum profiles: Sv along the moving cut from a fresh DMRG of each (Delta, N) with the same parameters as tebd_kick.py (chi 192), saved as svac_D*_w*.npz; free reference Sv exact;
- window: the stored free eps = 1 mix series, as before;
- sigma: as before (null, chi, dt), plus the |th 0.4 - th 0.6|/2 and |primary - plain 5-point| terms of the free-chain rule.
Decision rule unchanged ("resolved" = > 3 sigma at >= 2 widths). Both the old and the new numbers will be reported.

## RE-ANALYSIS RESULT with the corrected estimator (23 Dec 2026, 13:55; reanalysis_output.txt)
Vacuum profiles from fresh DMRG (svac_D*_w*.npz; chi 192, same settings; single-threaded BLAS, which cut the DMRG time from over an hour to 5-7 min: the first attempt was killed after 68 min of two jobs fighting over 2 cores).
dR_m at th = 0.5 (sigma = max(null, th, 5pt, chi, dt)):
- w = 8, Delta = -0.5: e +0.00145 (4.5 sigma), j -0.00113 (3.8 sigma), mix +0.00017 (0.6 sigma).
- w = 8, Delta = +0.5 (no dt/2 run): e -0.00056 (4.5 sigma), j -0.00072 (2.0 sigma), mix -0.00064 (3.5 sigma).
- w = 12, Delta = -0.5 (full budget): e +0.00008 (0.1 sigma), j -0.00099 (0.9 sigma), mix -0.00045 (0.4 sigma); sigma about 1e-3, set by the dt/2 shift.
- w = 12, Delta = +0.5 (null and th only): e -0.00007, j +0.00033, mix +0.00013 (0.3-0.5 sigma).
- Null (Delta = 0 vs exact free chain): w = 8 about 1e-5; w = 12 at most 1.8e-4. Much cleaner than with the old estimator.
Verdict unchanged: nothing passes "> 3 sigma at >= 2 widths". With the corrected estimator and matched kick strength, the interacting and free chains agree at w = 12 within about 1e-3 for Delta = +-0.5 in all three definitions; at w = 8 there are definition-dependent offsets of order 1e-3 (at Delta = -0.5 of opposite sign in e and j, cancelling in mix) that do not persist to w = 12. Since the free chain's own R - 1 is C/w^2 with C of order 1 (0.009-0.024 at w = 8, 0.005-0.011 at w = 12), the interaction changes R - 1 by at most about 10-20% at these widths.
