# Interacting QNEC kick scan: referee summary (2026-12-21)

The pre-registered plan is referee/plan_interacting_qnec/REPORT.md. The referee (an independent, sceptical pass) read RESULTS.md (including its CORRECTION), QUEUE.txt, DONE.txt, NOTES.txt, results.txt, free_rate_output.txt, diagnostics/*, tebd_kick.py, free_open.py and run_next.py.

The new referee check is diagnostics/referee_free_matched.py, with output in diagnostics/referee_free_matched.txt. It runs exact free fermions with hopping equal to v (velocity = v), in a geometry identical to each TEBD item: the same N, x0, xc0 and t0, sampling every 1/v, and the same estimators. It takes about 20 s in total.

## 1. Independent verification

**Velocity and Luttinger parameter.** v = pi sqrt(1-D^2)/(2 arccos D) and K = pi/(2(pi - arccos D)):

| Delta | v | K | 4K-2 |
|---|---|---|---|
| -0.5 | 0.64952 | 1.5 | 4.0 |
| -0.25 | 0.83408 | 1.19 | 2.77 |
| 0 | 1 | 1 | 2.0 |
| +0.25 | 1.15386 | 0.86 | 1.45 |
| +0.5 | 1.29904 | 0.75 | 1.0 |

**Old raw rows times v.** A2 gives 0.9386 / 0.9199 / 0.9345 and A3 gives 0.9248 / 0.9339 / 0.9293. Both match NOTES.

**EXACT rows.** Re-derived independently in the scan geometry, and they reproduce to 5 digits:
- w=8: 0.92507 / 0.94180 / 0.93069
- w=12: 0.95739 / 0.96617 / 0.95672

**TEBD accuracy where a check exists** (all two-site, "diffstep2"):

| Check | Largest difference | Share of \|R-1\| | Verdict |
|---|---|---|---|
| D1 vs EXACT | 1.5e-4 | <= 0.25% | PASSES the pre-registered 10% rule |
| E1 vs EXACT | 3.3e-4 | <= 0.8% | PASSES |
| D2 (chi 128) vs A3·v (chi 64) | 1.1e-3 | | Converged to ~1e-3 |
| D3 (chi 128) vs D3c (chi 192) | 1.4e-3 (e), 3e-4 (mix) | | Converged to ~1e-3 |

**Not checked:**
- E2, E3 and E4 (w=12, Delta != 0) have no chi=256 rerun. The signal shrinks roughly as v^2·w^-3, so E2 at Delta = -0.5 is the hardest case. A residual of a few 1e-3 cannot be excluded there, although E1 (the same chi, at v=1) is good to 3e-4.
- dt was never halved.
- The truncation per segment (~1e-7) is above the plan's 1e-10 target.
- "trunc" in results.txt covers only the last segment.

## 2. v-corrected R (two-site only; single-site is unusable, e.g. E1 1.48 and E4 0.68)

Each cell gives R(e) / R(j) / R(mix). The exponent p is fitted to |R-1| ~ w^-p from w=8 to w=12.

| Delta | w=8 (chi) | w=12 (chi 192) | \|R-1\| mix, w=8 -> 12 | p (e / j / mix) |
|---|---|---|---|---|
| -0.5 | 0.9239 / 0.9328 / 0.9283 (128) | 0.9628 / 0.9666 / 0.9647 | 0.0717 -> 0.0353 | 1.76 / 1.72 / 1.75 |
| -0.25 | 0.9212 / 0.9319 / 0.9265 (128) | 0.9573 / 0.9672 / 0.9628 | 0.0735 -> 0.0373 | 1.51 / 1.80 / 1.68 |
| 0 | 0.9250 / 0.9419 / 0.9305 (128) | 0.9577 / 0.9663 / 0.9567 | 0.0695 -> 0.0433 | 1.41 / 1.34 / 1.17 |
| +0.25 | 0.9229 / 0.9338 / 0.9281 (128) | not run | 0.0720 | n/a |
| +0.5 | 0.9238 / 0.9349 / 0.9288 (192) | 0.9595 / 0.9673 / 0.9620 | 0.0712 -> 0.0380 | 1.56 / 1.70 / 1.55 |

**Free chain at the same v, in the same geometry.** "Kick" is ambiguous, so both conventions are shown: eps·v = 1 and eps = 1.

| Delta | free p (mix) | TEBD - free, w=8 (mix) | TEBD - free, w=12 (mix) | largest \|TEBD - free\| for e or j |
|---|---|---|---|---|
| -0.5 | 1.57 / 1.54 | +0.001 / -0.003 | +0.003 / +0.002 | 0.008 |
| -0.25 | 1.79 / 1.65 | +0.001 / -0.000 | -0.001 / +0.000 | 0.010 (j, w=12) |
| 0 | 1.16 | 0.000 | 0.000 | 3e-4 |
| +0.5 | 1.54 / 1.56 | -0.002 / +0.001 | -0.001 / +0.000 | 0.003 |

## 3. Assessment

**Key finding: the "free chain is the outlier" reading in NOTES is a geometry and sampling artefact.**
- Run in the TEBD geometry at the interacting v, the free chain gives p = 1.54-1.79, just like the interacting chains.
- Each interacting R(mix) equals the matched free value to within 0.003. That is the same size as the eps-convention ambiguity (0.001-0.004) and the unverified w=12 chi error.
- The v=1 row simply has a low point at w=12.

**Two-point rates carry no information about the exponent.** On a unit-step width grid, the exact free chain at v=1 (referee_free_matched.txt) gives:

| T_kk | \|R-1\| for w = 8, 9, 10, 11, 12, 13, 14, 16, 20 | Behaviour |
|---|---|---|
| mix | 0.069, 0.057, 0.061, 0.040, 0.043, 0.030, 0.033, 0.028, 0.021 | Odd/even sawtooth, local p from -1.0 to +4.6 |
| e | | Monotone, but local p 0.6-2.1 |
| j | | Non-monotone |

- Moving the core threshold from 0.5 to 0.3 shifts the w=12 R(mix) by 0.011, about 25% of |R-1|.
- Causes: the median runs over only 4-7 samples, and the packet centre sits at different sub-site offsets from the cut grid (integer x0 and xc0, and v·t0). This is the "half-site offset" pitfall named in the plan.
- The local exponents previously quoted (1.16 / 1.57 / 1.17 / 1.39) are this noise sampled on steps of 4.

**Geometry differences between Delta values matter at the 1e-2 level in R.** N, x0, xc0 and the left-/right-mover separation (2v·t0 + 5w) all depend on v. TEBD rows at different Delta must therefore be compared through matched free references, never against the v=1 row.

**"Same kick" is ambiguous.** The choice between eps = 1 and eps·v = 1 moves R by up to 0.004. This is comparable with any interaction effect seen.

## 4. Conclusion (within the pre-registered limits)

**Does R approach 1?** Yes. For every Delta in {-0.5, -0.25, 0, +0.5} and all three T_kk definitions, two-site R moves toward 1 between w=8 and w=12, and |R-1| falls from about 0.07 to about 0.035-0.043. Where checked, this is resolved well beyond the TEBD error.

**How fast?** Not determined. A two-point exponent cannot be read at the current estimator noise. The exact free chain itself gives no stable exponent at w <= 20 (fitted p ≈ 1.3-1.4 over 8-20).

**Does the rate depend on Delta?** No dependence is resolved. At w <= 12, every interacting value agrees with a free chain of the same velocity in the same geometry to within about 0.003 in R(mix) and about 0.01 in R(e) or R(j). No interaction-specific effect is established.

**Pre-stated K/umklapp ordering prediction** (repulsion closes slower; exponent 4K-2):
- It is untested: neither supported nor refuted.
- The "NOT SUPPORTED" line in NOTES.txt compared against the v=1 geometry and should be withdrawn.

**What this summary does not claim:** no QNEC violation (all R < 1), no gravity reading, and no novelty claim (the INSPIRE citation search is still outstanding).

## 5. Next steps to resolve Delta-dependence

1. **Fix the estimator first, on the exact free chain.** Options:
   - Average over several sub-site packet offsets (for example x0 + {0, 1/4, 1/2, 3/4}, or sample times shifted by fractions of 1/v).
   - Use more core samples, or an integrated form: compare ∫(S''+6S'^2) with 2π∫T over the core.
   - Require smooth, monotone local exponents on a unit-step w grid before any TEBD use.
2. **Make the primary observable dR_int(w) = R_TEBD(Delta, w) - R_free(v(Delta), w)** in identical geometry, with both kick conventions. Then test whether dR_int scales as w^-(4K-2) (umklapp) or w^-2. That needs dR_int to be resolved well above about 1e-3.
3. **Accuracy at w=12:** run a chi=256 check for E2 (Delta = -0.5) and a dt/2 check at one Delta != 0. Report cumulative truncation, not last-segment.
4. **More widths:** at least 4 widths (for example 8, 10, 12, 14, 16) at Delta = 0 and ±0.5. w=16 likely needs chi >= 256 and over 4 h per point on 2 cores.
5. **Fix the eps convention in advance**, and either run the still-pending RING item or drop it from QUEUE.
6. **Run the INSPIRE citation search** before any write-up.
