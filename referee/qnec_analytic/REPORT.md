# Referee report: qnec/analytic/ (lattice correction to chiral thermal QNEC saturation)
Files: check_analytic.py (+_output.txt), check_split.py (+_output.txt). Nothing outside this folder was edited.

## 1. Derivation: CORRECT (minor: docstrings)
- Done independently from closed forms: int_0^inf x^n/(e^x+1) = (1-2^-n) n! zeta(n+1), and the identity int x^m sigma = 2(m+2)/(m+1) int_0 x^(m+1) f.
  - This gives I0 = pi^2/3, I2 = 7pi^4/45, int x^3 f = 7pi^4/120, all checked numerically to 1e-10.
  - s = s0[1 + (7pi^2/15) kappa T^2] and e = e0[1 + (7pi^2/10) kappa T^2], so R - 1 = (7pi^2/30) kappa T^2. Cos band: kappa = 1/2 (dp/deps = 1/sqrt(1-eps^2)).
- Units are OK: v_F = 1, a = 1, hopping 1/2, and T is in units of the half-bandwidth. s0 = pi/(6 beta) and e0 = pi/(12 beta^2) are the c = 1 chiral values.
- A cleaner statement: with P = Ts - e, R - 1 is exactly the relative T^2 correction to the chiral pressure (free energy). For fermions this is P = P0[1 + (7pi^2/30) kappa T^2].
- MINOR: the docstrings contradict themselves and the results.
  - lattice_correction.py says I2 = 7pi^4/30, and its closed-form check prints "?".
  - sign_check.py quotes 7pi^2/60 and 7pi^2/20 before correcting itself.
  - RESULTS.md is right. "Digit for digit" overstates the match: it is 3 decimals at L = 3 beta, and 1.01327 vs 1.013248 at L = 100.

## 2. Interval-to-thermodynamics identification: LEGITIMATE
- check_split.py, beta = 10:
  - With S_chiral - S_vac/2, S' = 0.053824 for L = 100 to 400. This equals the exact s, and R goes 1.013272, 1.013255, 1.013251, approaching 1.013248.
  - Without the split, S' = s + 1/(6L) to 1e-6, and R converges to the same limit but slowly.
- The vacuum half has no visible lattice correction to S'. It is only a finite-L device.
- Caveat: the entanglement adds nothing beyond extensivity (S' -> s). The result is pure thermodynamics.

## 3. Meaning of "QNEC violated": MAJOR
- The (6/c) S'^2 form is a CFT theorem. For non-conformal theories only S'' <= 2pi T_kk is proven, and here it is trivially satisfied (S'' -> 0, T_kk > 0).
  - Banerjee-Roy 2404.16946 (HTML, sec. 4 read) state that no interpolating QNEC exists in the literature, and they use only the weak form.
- Lorentz-invariant counterexample: massless Dirac plus massive Dirac (m = 1). The same ratio with c = c_IR = 1 gives R = 1.96 / 1.58 / 1.08 at beta = 0.5 / 2 / 5. With c_UV = 2 it gives R < 1.
  - So the "violation" means c_eff(T) > c_IR. It is not a lattice-specific breakdown of a theorem.
- The result depends on the definition of T_kk. Leading coefficient of R - 1, in units of kappa T^2, with exact-band numbers:

| T_kk definition | coefficient | exact band |
|---|---|---|
| energy density e | 7pi^2/30 | |
| energy current j_E (exactly pi T^2/12 for any band) | 14pi^2/15 | |
| (e+P)/2 = Ts/2 | 7pi^2/15 | |
| (e + Pi)/2 | 7pi^2/60 | |
| crystal-momentum density Pi (relative to k_F) | 0 | cos-band R = 0.99825 / 0.99995 / 0.999997 at beta = 10 / 20 / 40, so the QNEC is satisfied |

- The sign is not definition-independent. Pi is non-local on the lattice, but it is the natural null-translation generator.
- MINOR: "subluminal violates" holds only at low T. For the cos band, R[e] = 0.96 at beta = 1 and 0.85 at beta = 0.5.
- The sinh band has R < 1 for every definition and every T tested.

## 4. Generality
- Bosons, verified: R - 1 = (2pi^2/15) kappa T^2. Lattice phonon eps = 2 sin(p/2), kappa = 1/8: (R-1) beta^2 = 0.1685 / 0.1654 / 0.1647 against 0.1645.
  - General free-particle rule: R - 1 = (kappa T^2/3) <x^3>/<x>.
- Interacting Luttinger liquid: not computed. By section 1, R - 1 equals the T^2 correction to the chiral free energy.
  - That correction comes from the chiral T_--^2 irrelevant coupling (first order) and from band curvature (second order).
  - Its sign is set by those couplings, not by "subluminality" alone. Unproven.

## 5. Novelty: LOW-MODERATE
- Read:
  - 2404.16946: abstract plus sec. 4 (TTbar, weak QNEC only, no violation).
  - 1907.06650: abstract (Grumiller et al., BMS-invariant energy conditions, no dispersion).
  - 2510.26247: abstract.
  - 2605.18964: partial text (lecture notes, nothing relevant).
- Titles only: 1007.1428, 1206.1047, 1612.01557, 1710.09837, 2009.07040, 2007.15025, 1910.07594, 2007.10367, 2601.10213.
- I found no paper on QNEC with lattice or curved-dispersion thermal states.
- The maths is a textbook Sommerfeld expansion. Any novelty lies in the framing, which needs the caveats in section 3.
