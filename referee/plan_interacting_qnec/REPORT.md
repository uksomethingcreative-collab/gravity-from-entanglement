# Referee: plan for a dynamical XXZ QNEC test. Verdict: MODIFY

## 1. Meaningful?
Only as a **CFT-limit test**. XXZ with |Delta| < 1 flows to a c=1 boson, so the strong QNEC is a theorem of the IR theory. The lattice has no theorem. The question is whether R = (S''+6S'^2)/(2pi T) goes to 1 as sigma/a grows.
- **Trivially expected:** local-operator or one-particle packets give R ~ 0.2, which passes and teaches nothing. The weak form S'' <= 2pi T is uninformative.
- **Informative:**
  - **State:** use one that saturates in the CFT. U = exp(-i eps sum_j f_j h_j)|0> with smooth even f is a Virasoro coherent state. One gate layer; Gaussian at Delta=0; splits 1/2-1/2. Measure on the separated right-mover.
  - **Amplitude:** eps must be O(1). At linear order, dS'' = 2pi dT is just the first law, already covered by Corner 3.
  - **Observable:** the decay of R-1 with sigma. Candidate exponents:
    - 2, from band curvature and dimension-4 operators;
    - 4K-2, from umklapp (K = pi/(2(pi - arccos Delta)), so 1 at Delta=0.5), possibly only at second order.
  - **T_kk:** primary definition T_-- = (e + j_E/v)/2. Both are local, and j_E is conserved. Report e-only and j_E-only as a band, and claim only trends that survive it.

## 2. Pitfalls
- **S'' error:** require discarded weight <= 1e-10 and stability when chi is doubled and dt is halved. At Delta=0, TEBD must match the exact Gaussian result well below R-1. Kill the study if the error is above 10% of the signal.
- **Velocity:** use the Bethe value v. Sample at t_n = n/v so the cut advances one site per sample, and report the change for v +-1%.
- **Oscillations:** open-chain S has an alternating term (Laflorencie et al. 2006), and Friedel ripples sit at 2k_F = pi. Vacuum-subtract S and T, keep away from the edges, and compare single-site with even-only stencils.
- **Fractionalisation:** charged packets split with K-dependent charge and have nonlinear-dispersion pieces (2406.05009). Avoid them as the primary probe.
- **Half-site offsets:** these moved Corner 3 by 5-20%. Fix the convention in advance and calibrate it on the free control.
- **Finite size:** N=200 allows t < N/(2v). Avoid Delta -> +-1 (marginal logs; v -> 0).

## 3. Literature
No lattice/spin-chain/tensor-network QNEC study found; INSPIRE citation search still not done.
- 2212.02609 [abs]: free Dirac negative energy, no QNEC.
- 2509.01286 [abs]: review.
- 2510.13961 and 2510.26247 [abs]: analytic.
- Related XXZ dynamics:
  - 1107.4136 [abs]: tDMRG energy packets, ballistic at the sound velocity.
  - Collura-Calabrese 1302.4274 [abs]: local-quench entanglement.
  - 2406.05009 [abs]: fractionalisation.

## 4. Recommendation: MODIFY
1. **Exact free control:** kick state, N=800, sigma = 8-32, all T_kk definitions.
2. **TEBD:** N=200, Delta in {-0.5, -0.25, 0, 0.25, 0.5}, sigma in {8, 12, 16, 24}, one O(1) eps, single cut.
3. **Output:** R_core(sigma, Delta) with error bars from chi, dt, v and offset, plus the fitted exponent.

**Will claim:** whether the interacting chain approaches CFT saturation, the rate, and whether that rate depends on Delta.

**Won't claim:** a "QNEC violation", anything about non-CFTs, gravity, lattice-scale effects, or novelty before the citation search.
