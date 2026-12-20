# Oppenheim classical-quantum gravity: formulas for corner 2 (agent extraction, 20 Dec 2026; check against the PDFs before relying on them)

## Trade-off
- 2203.01982 Eq. (23): D1 D0^-1 D1^dag <= 2 D2 (as matrices).
- 2307.02557 Eqs. (4.12, 7.5): 4 D2 >= D0^-1, as kernels.
- So it is a kernel inequality, not a scalar one.

## Decoherence
- Coherence decays at rate D0 (L(a) - L(b))^2 (Eq. 14).
- Superposition |L>, |R>: lambda = 1/2 double-integral of D0(x,y)[...] (Eq. 43).
- Ultra-local kernel: lambda = 2 D0 M^2 / V.

## Diffusion
- E[u u] = 2 D2 delta(t - t') (Eq. 40). Force noise from Eq. (42).
- Test mass of N nucleons: sigma_a^2 ~ D2 G^2 / (r_N^4 N dT) (Eq. 45).

## Kernels
- Ultra-local: excluded.
- Discrete: D2 ∝ (l_P^3/m_P) m(x).
- Non-local / Diosi-Penrose-like: D0 ∝ 1/|x-y|, D2 = -l_P^2 D2 lap delta. This is minimal decoherence.

## Bounds
- 2203.01982 Eq. (47), non-local: 1e-9 >= l_P^2 D2 >= 1e-35 kg^2 s m^-1.
- Janse et al. 2403.08912: upper bound 1e-24, so the window is 1e-24 >= l_P^2 D2 >= 1e-35. The best figure of merit is an atom interferometer.
- Discrete: 1e-16 >= (l_P^3/m_P) D2 >= 1e-25.

## Strain noise
- Hirotani & Matsumura 2603.29230: strain PSD S^2 = S_D^2 + S_N^2, with minimum strain independent of D0.
- LIGO: 1e-107 < D0 < 1e-69 Hz^-4 (local kernels, UV cutoff).
- No link found to Verlinde-Zurek or the Holometer.

## BMV
- No published rate found.
- The agent's rough estimate, lambda ~ M^2/(R l_P^2 D2) with R ~ 1 um at the upper bound, gives about 1e2 per second. That would wash out BMV (2.5 s), but it is unverified: the N_lambda and R_lambda factors are unresolved.
