# Referee report: jitter/ (capacity of entanglement, C/S, and the VZ reading)
Scripts and outputs in this folder. Nothing outside referee/jitter/ was edited.

## Summary of verdicts
| item | verdict | severity |
|---|---|---|
| 1. Per-mode S, C formulas (boson, fermion) | correct | none |
| 2. Symplectic eigenvalues, precision, clipping | correct; no bias | none |
| 3. 1+1D fermions, C = S at leading log | correct; slope offset is a finite-chain effect | minor wording |
| 4a. Stencils and normalisation | correct | minor labelling |
| 4b. Box size (3D L=20, 2D L=56) | 3D fine (~1%); 2D drifts 1-2% with L | minor |
| 4c. 3D finite R and fits | finite-R totals understate the area-coefficient ratio | moderate |
| 4d. "C/S nearly fixed" claim | fair within cubic stencils, not across sharp cutoffs (already partly corrected in step 3) | moderate |
| 5. Radial lattice | Hamiltonian right; l-truncation biases it; converged value 5.02, not 4.98 | minor |
| 6. Reading: jitter 3.5-5x VZ | rests on an unproven identification; consistent induced-gravity scheme gives 1 | major (overclaim risk) |

## 1. Formulas (check_formulas.py)
- Thermal single mode, explicit Fock density matrix, n = 1e-6 to 20: S and Var(-log rho) match the formulas to 10 digits.
- Two coupled oscillators: ground state found by brute-force diagonalisation in a truncated Fock space, traced to one mode. This matches the formula with nu = sqrt(<x^2><p^2>) (the code's convention).
- The fermion formula also matches.

## 2. Precision (check_precision.py)
- The non-symmetric eig(X_A P_A) agrees with the symmetric X^1/2 P X^1/2 route to 4e-14 (2D R=16, 3D R=6).
- Moving the clip from 1e-15 to 1e-10 changes C/S by about 1e-6.
- mpmath at 40 digits (radial chain, l = 0, 30, 300, 1500) agrees with float64 to better than 1e-5 relative, at negligible weight.
- Worth recording: about 50% of C (3D, R=6) comes from weakly entangled modes with n < 0.01, though almost none from n < 1e-4. Per mode, C/S is about ln(1/n). So C/S is set by the tail of weakly entangled modes, which explains why it depends on the regulator.

## 3. Fermions (check_fermion.py)
- On the infinite chain, the local slopes of S and C are both 0.3333 from l = 16 to 2048.
- The 0.322 / 0.325 values come from the open N = 1200 chain (finite-size bending). C = S at leading log is confirmed.
- C/S tends to 1 only logarithmically (0.94 at l = 2048) because the constant terms differ.

## 4. Regulators (check_stencils.py, check_stencils3d_inf.py, check_2d_box.py)
- **Stencils.** All are normalised to k^2 to O(k^2), isotropically, and are positive definite. The 3D 'face-diag' weights (4, -1/3, -1/6) are right. Two labelling errors:
  - The docstring says "12 neighbours"; the stencil has 18.
  - It is not "NN plus face diagonals". Its UV bandwidth is max omega^2 = 5.3, against 12 (NN) and 16 (4th order), and S ranks with that bandwidth.
- **3D box.** In infinite volume (FFT, k=0 dropped, converged in M to 1e-3), NN at R=6 gives C/S 3.611 and S 13.23, against 3.636 and 13.09 for Dirichlet L=20. The edge artefacts are therefore about 1%.
  - Caution: with a tiny mass and k=0 kept, the zero-mode constant in X badly distorts C/S (M=64 gives 3.28). Avoid that route.
- **3D larger R (to 10).** C/S at R=10: NN 3.60, 4th 3.48, face 3.74. The spread is unchanged.
  - Quadratic fits over R >= 6 give area-coefficient ratios of 3.93, 3.79 and 3.95, about 5-10% above the finite-R totals.
  - The jagged lattice spheres make these fits unstable (S coefficient 0.27-0.38 depending on the window).
  - RESULTS compares cubic finite-R totals (3.5-3.8) with the radial fitted area ratio (5.0). The like-for-like gap is smaller, roughly 3.8-4.0 against 5.0, but still real.
- **2D.** C/S and the linear-fit slope ratio drift 1-2% between L = 40, 56 and 80 (NN slope ratio 2.80 / 2.69 / 2.66). The fit form matters at L = 40 (up to 10%), less so at L >= 56. The NN-to-4th gap (about 2.7%) persists, so it is real.
  - The "mass m^2 = 0.01, IR only" case has mR of about 1.6, so it is not IR only. It moves C/S by +3.5%, which is more than the regulator spread.
- **Claim.** "S moves up to 1.9x while C/S moves about ±4%" holds: 4th/face S ratio 1.86 in infinite volume, C/S 3.48-3.74. But this holds within one hand-picked family. The radial (also sharp) cutoff gives 5.0. Step 2's sentence "the jitter-to-gravity ratio is nearly fixed" should be marked as superseded.

## 5. Radial (check_radial.py)
- The Hamiltonian is correct: j = 1 diagonal 9/4 + l(l+1), off-diagonal -(j+1/2)^2/(j(j+1)), Dirichlet at N+1.
- The convergence test never fired: there is no "converged" line in radial_output.txt, so the sum stopped at lmax = 2000.
  - The large-l tail (C_l ~ l^-2.6) is truncated more for larger n. That truncation is what causes the 5.020 to 5.004 drift.
  - With lmax = 4000 plus a power-law tail, C/S = 5.022, flat for n = 10-40, identical at N = 120 and 240.
  - Area coefficients: S 0.2954, C 1.484, ratio 5.02 (with or without a ln n term).

## 6. Reading (major)
- **(a) The key step is assumed, not shown.** The step alpha ∝ C/S assumes the induced 1/4G equals the lattice area coefficient of S.
  - That identification (Susskind-Uglum, Jacobson; the Sakharov picture) is established in heat-kernel/conical regularisation, which is exactly where C/S = 1.
  - For a lattice cutoff, nobody has shown that the effective-action 1/G_ind equals the lattice entanglement area term. So "3.5-5x enhancement" is a conditional guess, and the only internally consistent scheme known gives 1.
- **(b) Matter content.**
  - The ratio is an S-weighted average over species: fermions about 2.9, gauge fields with contact/edge terms, and non-minimal xi R phi^2 couplings that shift 1/G_ind without shifting the entanglement.
  - A bare 1/G or graviton term enters <K> with fluctuation properties nobody knows. Either can move or dilute the ratio arbitrarily.
- **(c) VZ's conversion step.** VZ's conversion from Delta K to delta L uses G; that step is assumed unchanged. Alpha also carries O(1) model factors, and the bounds depend on the IR modelling (LIGO alpha < 3 vs < 0.1). A factor of 3.5-5 is comparable to those ambiguities, so "pushes harder on bounds" is overstated.
- **Suggested wording.** "If one identifies 1/4G with the lattice area coefficient of free-field entanglement, the VZ amplitude would scale by C/S, which is 3.5-5 for sharp cutoffs and 1 for heat-kernel or holographic cutoffs. Whether that identification holds outside the heat-kernel scheme is open."

Minor: regulators_output.txt has capacity.py's output prepended (a run artefact).
