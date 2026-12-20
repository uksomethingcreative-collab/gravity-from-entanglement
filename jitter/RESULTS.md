# Space jitter from the balance: step 1, does the wobble equal the average? (capacity.py)
Verlinde-Zurek (VZ) assume that for the vacuum of a region, Var(K) = <K>, with K = -log rho_A. That is C = S, where C is the 'capacity of entanglement'. Both scale as A/4G, which sets the predicted interferometer noise (dL/L)^2 ~ l_p/L.

| system | C/S |
|---|---|
| 1D free fermions, interval 8 -> 256 sites | 0.87 -> 0.93; slopes vs ln l: S 0.322, C 0.325 (2D CFT: both 1/3), so the slope ratio is 1.009 |
| 2D massless scalar, disks R = 3-16 | 2.68-2.71 |
| 3D massless scalar, balls R = 2-6 | 3.47 -> 3.64 |

- **1+1D:** C = S at leading log, as expected for 2D CFT.
- **Higher dimensions, free fields:** the area-law coefficients differ, with C/S of about 2.7 (2D) and 3.6 (3D) on this lattice.

## Literature (agent check, 20 Dec 2026)
All of the above is known; running it here validates the code but is not a result.
- de Boer, Jarvela & Keski-Vakkuri 1807.07357 give lattice C/S of about 3 (d = 3 scalar), about 5 (d = 4) and about 2.9 (d = 3 fermion). With heat-kernel regularisation C/S = 1. In holography it is 1 (Einstein gravity) and c/a in general. The ratio is regulator-dependent and not universal.
- Arias, Di Giulio, Keski-Vakkuri & Tonni 2301.02117 cover the 1+1D chains. Mohammadi Mozaffar 2407.16028 covers the 3+1 ball (ratio about 4.9).
- VZ: 1902.08207 (interferometers) and 1911.02018 (AdS/CFT); Zurek 2012.05870 (pixellon); 2208.01059 (shockwaves).
- Bounds (2209.07543): LIGO alpha < 3 (with IR cutoff) or < 0.1 (without); Holometer alpha < 0.7.
- GQuEST: 2404.07524, PRX 15, 011034 (2025). Designed; no results found.
- Banks & Draper 2404.13684 find a = 1 near horizons.
- No paper found linking VZ fluctuations to Oppenheim's decoherence-diffusion trade-off, or framing them as noise around Jacobson's equilibrium.

## Possible next corners
1. **Induced gravity sets the noise level.** If 1/4G comes from matter fields' entanglement (Sakharov / Jacobson species picture, as in settling/), then <K> = A/4G while Var(K) = (C/S)(A/4G). VZ's noise strength alpha would then scale with the matter content's C/S (about 3.6 for a free scalar here) rather than being 1. The caveat is that both numbers depend on the regulator (heat kernel gives 1), so the question is whether any regulator-independent combination survives.
2. **The Oppenheim link.** The 'balance on averages plus noise' version must satisfy Oppenheim's trade-off (decoherence x diffusion >= bound). Is modular-energy noise of the VZ size enough to satisfy it, and what decoherence does it then imply for BMV-type experiments?
