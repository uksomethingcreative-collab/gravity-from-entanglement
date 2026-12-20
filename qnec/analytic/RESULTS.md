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
- That reproduces, digit for digit, the referee's direct entanglement measurement on the lattice (1.013 / 1.003 / 1.0007).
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
