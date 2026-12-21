# Pre-referee: step-2 plan, dR(w) = R_TEBD - R_free(v)

Verdict: **MODIFY, then GO.**

**(1) Kick convention.** Use **eps = 1 in both**. Both chains have h_b = e0 + (v/2pi)(T+Tbar) + irrelevant, so equal eps gives the same CFT displacement eps v. Drop eps v = 1: it is a different kick. Delta S^zS^z adds only irrelevant operators, which is what dR measures. Prefer dR over fitting R_TEBD to 1: free |R-1| ~ 0.026 at w=12 swamps any interaction effect.

**Pre-registered prediction is likely mis-stated.** Umklapp cos(4phi) lies outside the vacuum/U(1) module, so its first-order cross term with a current-coherent state should vanish. The expected scaling is then g^2 w^-2(4K-2): w^-2 at +0.5 and w^-8 at -0.5. Generic dimension-4 terms (T^2, TTbar, with coefficients depending on Delta) give c(Delta) w^-2 at both. So "w^-2 vs w^-(4K-2)" probably cannot be told apart at +0.5, and the -0.5 run tests only the generic term. Re-derive this first, or test "dR ∝ c(Delta) w^-2".

**(2) Signal vs error.** Old matched differences are ≤0.003 (mix). If dR ~ c w^-2, it is ~1e-3 at w=10-12. Errors are ~1e-3 at w=8 (chi) and unknown at w=12 for Delta ≠ 0. Over w = 8-12, sigma_p ≈ 3.5 × (relative error). Telling exponents apart by Δp=1 at 3σ needs each dR at ≥10σ, which needs ~1e-4 errors. Not reachable. **The likely honest outcome is an upper bound.**

**(3) Estimator.**
- final_estimator.Rint has **no factor v and uses Tj, not Tj/v**. The port must add both, and must reproduce the v=1 values exactly.
- Fix the integration window from the **free** series, by sample index, and apply it to both. A T-dependent 0.05 threshold lets window edges differ. Report thresholds 0.02 and 0.1 as a systematic.
- Single offset is OK for a difference. Also run free at 4 offsets to bound the offset × dR contamination.
- Report e and j separately. Old e/j differences (0.008-0.010) exceed mix.

**(4) Budget (~15-18 h for 9 points).** Every run must **save raw dS, Te, Tj**. Priorities:
1. Delta=0 w=8 chi128 null rerun (~1 h). Validates port and pipeline.
2. ±0.5 at w=8, chi 128 and 192, plus one dt/2 run. (dtn = 0.385 at -0.5 is unchecked.)
3. ±0.5 at w=12 chi192, plus chi256 for -0.5.
4. w=10.
5. Delta=0 at w=12 null.

**(5) Pre-registered claims.**
- Null: |dR(Delta=0)| ≤ 5e-4. Otherwise stop and debug.
- Error per point: sigma = max(chi, dt, null) differences.
- "Interaction effect resolved" only if |dR| > 3sigma at ≥2 widths for one Delta.
- Exponent reported only if all 3 widths are ≥5sigma and sigma_p < 0.5. Otherwise state |dR| < bound, exponent undetermined.
- If ±0.5 is null, try Delta = +0.75 (K ≈ 0.63) rather than more widths.
