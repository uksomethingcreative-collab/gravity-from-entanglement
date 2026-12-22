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
