# Referee report: step 2 umklapp hypothesis and recorded prediction (22 Dec 2026)

Scope: qnec/kick/step2/NOTES.md (last section), common.py, ../tebd_kick.py. Only short checks were run, all free-chain or on saved raw data. The scripts are in this folder: decomp.py, amp.py, amp2.py. NOTES.md was not changed.

## 0. Headline: the free reference is not amplitude-matched. This confound is larger than dR itself.

- The TEBD kick is exp(-i eps sum f_b h_b(Delta)), with h_b the full XXZ bond (velocity v). In the continuum this is a conformal displacement of size eps*v(Delta)*f.
- The free reference uses a chain with hopping lam = v but kicks with the *unscaled* bond (common.py: A = H*f/lam), so its displacement is eps*1*f.
- So the two states differ in kick amplitude by a factor v(Delta): 0.650 at Delta = -0.5 and 1.299 at Delta = +0.5. At Delta = 0 they agree, which is why the null check could not catch this.
- Check on saved raw data (decomp.py, th = 0.3): the TEBD/free ratio of the window energy is 0.642 (-0.5, w = 8), 0.644 (-0.5, w = 12) and 1.312 (+0.5, w = 8). The S-side numerator shifts by the same amount.
- Re-running the free chain at eps = v(Delta) (amp2.py) reproduces the TEBD window energy to 0.1%. The bisection gives eps_match = 0.650 and 1.300, i.e. exactly v.
- The free chain's own R depends on eps. R_free(eps = v) - R_free(eps = 1), th = 0.3, e / j / mix:

| point | amplitude-mismatch shift | observed dR (as pre-registered) | residual R_TEBD - R_free(eps = v) |
|---|---|---|---|
| -0.5, w = 8 | +0.00324 / +0.00283 / +0.00305 | +0.00384 / +0.00101 / +0.00244 | +0.0006 / -0.0018 / -0.0006 |
| -0.5, w = 12 | +0.00125 / +0.00120 / +0.00122 | +0.00059 / -0.00009 / +0.00025 | -0.0007 / -0.0013 / -0.0010 |
| +0.5, w = 8 | -0.00252 / -0.00239 / -0.00246 | -0.0022 / -0.0013 / -0.0018 | +0.0003 / +0.0011 / +0.0007 |

- The signs of dR (positive at -0.5, negative at +0.5) and most of the w = 8 magnitudes are explained by the free chain alone at the matched amplitude. No interaction effect is needed for that.
- The mismatch term falls as about w^-2.2 (ratio 0.40 to 0.42 from w = 8 to 12 at both Delta).
- The interaction residual is a different object. Its sign flips with Delta and it does not obviously fall with w (at -0.5, mix -0.0006 becomes -0.0010). But w = 12 has no error budget yet, so do not read much into this.
- Consequence: the observed "w^-4-like" drop at Delta = -0.5 is a near-cancellation between a decaying mismatch term (+) and a residual (-). It is not evidence for a dimension-6 operator.

## 1. Sign convention, K and v: correct

- TeNPy XXZChain (source checked): H = sum Jxx/2 (S+S- + h.c.) + Jz SzSz, with Jxx = 1 and Jz = Delta. So H = sum (SxSx + SySy + Delta SzSz), the same as hbond() in tebd_kick.py.
- Delta = +1 is the Heisenberg antiferromagnet and Delta = -1 the ferromagnet.
- Delta > 0 is repulsive in fermion language (K < 1); Delta < 0 is attractive (K > 1).
- K = pi/(2(pi - arccos Delta)) is the standard Giamarchi-convention result (K = 1 free, 1/2 Heisenberg, infinite at the ferromagnet). It gives K = 3/2 at -0.5 and 3/4 at +0.5. Correct.
- v = (pi/2) sin(gamma)/gamma with gamma = arccos Delta. This gives 1 at Delta = 0 and pi/2 at Delta = 1 (des Cloizeaux-Pearson), consistent with the same convention. Confident.

## 2. Umklapp dimension: 4K is right, but its first-order contribution vanishes

- In this convention umklapp is cos(4 phi) with scaling dimension 4K. It is marginal at Heisenberg (K = 1/2) and has dimension 4 at the free point.
- At Delta = -0.5 the dimension is 6; at Delta = +0.5 it is 3.
- In Lukyanov's notation (Nucl. Phys. B 522 (1998) 533) this is 2/eta with eta = 1 - arccos(Delta)/pi, i.e. 4K = 1/(1 - gamma/pi). Lukyanov also gives the amplitudes of this operator and of the dimension-4 operators. I am sure of the dimension; I quote his amplitude conventions from memory and have not checked them here.
- **The problem: w^-(4K-2) assumes a correction at first order in the umklapp coupling.** cos(4 phi) is charged under the phi-shift symmetry of the Gaussian theory (lattice translation acts as phi -> phi + pi/2).
- The vacuum, the stress-tensor kick and the observables (S, e, j) are all neutral. So the first-order term <...cos 4phi...> vanishes in the bulk.
- This holds whether the umklapp comes from H or from the umklapp part of the lattice kick generator.
- First order survives only through the open boundary (<cos 4phi> ~ x^-4K). The packet sits about 80 sites or more from the edge, so this is negligible.
- The leading umklapp effect is second order: dR ~ w^-(8K-4). That is w^-8 at -0.5 (negligible) and w^-2 at +0.5.
- At Delta = 1/2 exactly, 2(4K) - 2 = 4. The cos x cos operator product contains T Tbar, so this is a resonance with the dimension-4 terms. Expect w^-2 log w there, and Lukyanov-type amplitudes have poles at such points (moderately confident).
- So the hypothesis' w^-1 at +0.5 and w^-4 at -0.5 are, in my view, both wrong at leading order.

## 3. Other irrelevant operators, and what cancels in dR

- At half filling the spin-flip symmetry forbids dimension-3 terms such as (d phi)^3. In the free chain the band curvature vanishes at k_F = pi/2 (sin q = q - q^3/6).
- The leading generic operators have dimension 4:
  - T^2 + Tbar^2 (the q^3 term of the dispersion, present at Delta = 0);
  - T Tbar (zero for free fermions, nonzero for Delta != 0).
- Each enters at first order and gives relative corrections of about w^-2. They act through H, through the lattice kick generator (h_b = T + Tbar + dimension-4 pieces + derivatives), and through the lattice e and j operators.
- Their coefficients in units of v depend on Delta. So subtracting the free chain does not cancel them: the w^-2 term survives at both Delta, with amplitude proportional to [c_+(Delta) - c_+(0)] and c_-(Delta).
- The definition dependence (dR(e) about 4 x dR(j) at -0.5) also points to operator-level corrections in e and j, which are w^-2-type.
- Staggered pieces need separate care:
  - The dimerisation cos(2 phi) has dimension K, and entropy has alternating "unusual" corrections (exponent K/n for a boundary or half-line cut; Laflorencie et al. 2006; Calabrese et al. 2010).
  - These are suppressed here: the 1/4-1/2-1/4 and 1/8-3/8-3/8-1/8 filters kill (-1)^x in e and j, and the stride-2 differences plus pair averaging kill (-1)^n in S.
  - What remains is envelope-gradient leakage with K-dependent, non-integer exponents (K = 3/4, 3/2 and 1 differ, so these do not cancel either). Probably small, but it is a possible source of odd effective exponents from two widths.
- Most likely leading behaviour:
  - dR as pre-registered: dominated by the amplitude mismatch, about w^-2.2 empirically at both Delta (it inherits the free chain's eps-dependence of R-1, which itself falls like w^-1.5 to w^-2 over w = 8-16).
  - Matched residual: w^-2 at both Delta, with w^-2 log w at +0.5 because of the resonance.
  - In no case do I expect w^-1 at +0.5 or a clean w^-4 at -0.5.

## 4. Is the recorded prediction a fair, falsifiable test?

- It is written down in advance, which is good. But as stated it does not test umklapp.
- (a) The outcome is controlled by the confound. The mismatch term alone predicts dR(+0.5, 12, mix) of about -0.00103, a ratio of about 0.42 against its own w = 8 value.
  - If the +0.0007 residual decays, the observed ratio lands around 0.5-0.6 and would "confirm" umklapp for the wrong reason.
  - If the residual persists, the ratio is about 0.2 and would "refute" it, also for the wrong reason.
- (b) The band does not separate the candidates. The predicted ratios are:

| candidate | ratio dR(12)/dR(8) |
|---|---|
| w^-1 | 0.67 |
| w^-1.5 | 0.54 |
| w^-2 log w | about 0.5 |
| w^-2 | 0.44 |

  The 0.5-0.8 band contains three of these. The +0.5 point also has a threshold spread of about 0.001 at w = 8 and no chi or dt budget yet, so sigma(ratio) is probably 0.15 or more.
- (c) The refutation branch (0.1-0.2) is weak: almost no story predicts that at +0.5.
- (d) The -0.5 benchmark ratio (0.10) is itself fragile. At th = 0.5 it is 0.26 (mix) and 0.33 (e), and there is no w = 12 error budget yet.

**Sharper version (suggested; record before the +0.5, w = 12 run finishes):**
1. Report two quantities: the pre-registered dR, and dR_m = R_TEBD - R_free(eps = v(Delta)). The second needs only cheap free-chain runs, which are already done above for the existing points.
2. Record numerical predictions for the mismatch part now: -0.00103 (mix), -0.00109 (e), -0.00097 (j) at +0.5, w = 12, th = 0.3.
3. For umklapp versus dimension-4, use dR_m. First-order umklapp predicts ratio 0.67 at +0.5; the w^-2 family predicts 0.44-0.5. A 3 sigma separation needs sigma(ratio) < 0.06, so the full budget (null, chi = 256, dt/2) is needed at both widths.
4. Better still, add a third width (w = 16, or w = 6 as a cheaper but dirtier point). From 8 to 16, w^-1 gives 0.50 and w^-2 gives 0.25, a factor-2 lever.
5. Whatever happens, the hypothesis text should be revised: first-order umklapp vanishes in the bulk by charge neutrality. It should not be the leading candidate.
6. The step-2 plan said "same kick (eps = 1 in both)". The authors should decide openly, and in writing, whether the matched-amplitude reference replaces or supplements the pre-registered one. Changing it silently after seeing data would be a protocol breach. Reporting both, with this report as the reason, is fine.

Confidence:
- Sections 0 and 1: high (direct numerical checks).
- Umklapp dimension 4K: high.
- First-order vanishing: high in the bulk.
- Resonance and log at Delta = 1/2: moderate.
- Lukyanov amplitude details: from memory, not checked.
