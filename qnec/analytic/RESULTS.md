# Lattice correction to QNEC saturation: exact result
**State.** Chiral thermal state (right movers at temperature T = 1/beta, left movers in vacuum) of free fermions. In a Lorentz-invariant continuum it saturates the 1+1D QNEC.
- For an interval L >> beta: S' = s (entropy density), S'' -> 0, T_kk = e (energy density).
- So R = (S'' + 6S'^2)/(2 pi T_kk) = 6 s^2/(2 pi e).

**Result (Sommerfeld expansion).** Near the Fermi point, take the density of states as g(eps) = (1/v)(1 + kappa eps^2 + ...), particle-hole symmetric. Then
- s = s0 [1 + (7 pi^2/15) kappa T^2]
- e = e0 [1 + (7 pi^2/10) kappa T^2]
- **R = 1 + (7 pi^2/30) kappa T^2 + O(T^4)**

These use I0 = int sigma = pi^2/3 and I2 = int x^2 sigma = 7 pi^4/45 for the fermionic mixing entropy sigma.

**Cosine band (eps = -cos k, the chain used throughout).** Near k_F, eps = sin p, so kappa = 1/2 and R = 1 + 7 pi^2/(60 beta^2) = 1 + 1.1515/beta^2.
- Exact lattice thermodynamics gives 1.013248 / 1.002960 / 1.000724 / 1.000180 at beta = 10 / 20 / 40 / 80.
- That reproduces, to 3 decimals at L = 3 beta (1.01327 vs 1.013248 at L = 100), the referee's direct entanglement measurement on the lattice (1.013 / 1.003 / 1.0007).
- The expansion converges to it (1.000720 at 40, 1.000180 at 80).
- The earlier fitted '1.3' included O(beta^-4) terms.

**The sign follows the dispersion** (sign_check.py):

| dispersion | kappa | measured R - 1 at beta = 10 / 20 / 40 | prediction |
|---|---|---|---|
| sin p (lattice; band flattens, slower than v away from k_F) | +1/2 | +1.3e-2 / +3.0e-3 / +7.2e-4 | +1.15e-2 / +2.88e-3 / +7.20e-4 |
| p (linear, Lorentz-invariant) | 0 | about 0 (quadrature noise 1e-7) | 0 |
| sinh p (faster than v away from k_F) | -1/2 | -1.05e-2 / -2.8e-3 / -7.2e-4 | -1.15e-2 / -2.88e-3 / -7.20e-4 |

**Reading.** In the saturating (thermal-chiral) case, the QNEC is sensitive to the sign of the Lorentz violation in the dispersion:
- Subluminal curvature (every nearest-neighbour lattice band) makes it fail at order (T/bandwidth)^2.
- Superluminal curvature makes it hold strictly.

This explains the referee's O((a/l)^2) overshoot. Status: unrefereed; novelty check pending.

# Referee check (referee/qnec_analytic/REPORT.md)
**Derivation correct** (independent closed forms; the docstring coefficients in the scripts were wrong and are now flagged).
- The interval-to-thermodynamics step is legitimate: S' -> s, with or without the half-vacuum subtraction.
- R - 1 is just the relative T^2 correction to the chiral pressure. The entanglement adds nothing beyond S' -> s, so this is pure thermodynamics.

**Framing withdrawn (major): 'the QNEC is violated on the lattice'.**
1. The bound with the (6/c)S'^2 term is proven only for CFTs; no version exists for non-conformal theories (Banerjee & Roy 2404.16946). The weak form S'' <= 2 pi T_kk is trivially satisfied here.
2. A Lorentz-invariant theory gives the same 'violation'. Massless plus massive Dirac fermions with c = c_IR = 1 give R = 1.96 / 1.58 / 1.08 at beta = 0.5 / 2 / 5. So R > 1 means the effective central charge at temperature T exceeds c_IR, not a failure of Lorentz invariance as such.
3. The result depends on the lattice definition of T_kk. Leading coefficient of R - 1 per kappa T^2:

| T_kk definition | coefficient |
|---|---|
| energy density e | 7pi^2/30 |
| energy current | 14pi^2/15 |
| Ts/2 | 7pi^2/15 |
| (e + Pi)/2 | 7pi^2/60 |
| crystal-momentum density Pi | 0 |

With Pi, the exact cos-band values are R = 0.99825 / 0.99995 at beta = 10 / 20, so the bound holds.

4. 'Subluminal violates' holds only at low T; for the cos band, R = 0.96 at beta = 1.

**Generality**
- Bosons: R - 1 = (2pi^2/15) kappa T^2. The lattice phonon (kappa = 1/8) gives (R - 1) beta^2 -> 0.1645.
- Free particles in general: R - 1 = (kappa T^2/3) <x^3>/<x>.
- Interacting Luttinger liquids: not computed.

**Novelty: low to moderate.** No paper on the QNEC with lattice or curved-dispersion thermal states was found, but the maths is a textbook Sommerfeld expansion.

**What survives.** A clean closed form for how far a chiral thermal lattice state sits from CFT-QNEC saturation under each T_kk definition. With the energy-density definition the gap is 7pi^2 kappa T^2/30, and with the crystal-momentum definition it is zero at this order. Read it as the effective central charge rising with temperature, not as a violation of a theorem.
