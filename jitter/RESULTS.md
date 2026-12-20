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

# Step 2: is there a grid-independent combination? (regulators.py, regulators3d.py)
Same continuum field (massless scalar), different lattice regularisations, each normalised to dispersion k^2 at small k.

**2D, L = 56, disks R = 4-16 (area-law slopes)**

| regulator | S slope | C slope | C/S |
|---|---|---|---|
| nearest neighbour | 0.503 | 1.354 | 2.694 |
| + diagonals (9-point) | 0.443 | 1.191 | 2.690 |
| 4th-order stencil | 0.559 | 1.463 | 2.620 |
| NN + mass m^2 = 0.01 (IR change, not a regulator change) | 0.474 | 1.322 | 2.787 |

**3D, L = 20, balls R = 3-6**

| regulator | S at R = 6 | C/S at R = 3 / 4 / 5 / 6 |
|---|---|---|
| nearest neighbour | 13.09 | 3.553 / 3.575 / 3.636 / 3.636 |
| 4th-order stencil | 14.94 | 3.429 / 3.451 / 3.509 / 3.509 |
| face diagonals | 7.96 | 3.764 / 3.743 / 3.755 / 3.781 |

**Finding.** Changing the grid moves the entropy coefficient, and with it the induced 1/G, by up to 26% in 2D and about 1.9x in 3D. The ratio C/S moves by only about 3% in 2D and about 7% in 3D (3.51-3.78).
- So across lattice-type (sharp, discrete) cutoffs the jitter-to-gravity ratio is nearly fixed: about 2.6-2.7 in 2D and about 3.5-3.8 in 3D for a free scalar.
- Smooth heat-kernel regularisation gives 1 (de Boer et al. 1807.07357), as does holographic Einstein gravity.

**Reading (tentative; superseded, see referee section).** If gravity is induced by matter entanglement with a physical, discrete-like cutoff, VZ-type jitter should be enhanced by C/S (about 3.5 for a scalar) relative to VZ's alpha = 1. A smooth or holographic cutoff gives 1. So the jitter strength would carry information about what kind of cutoff space has. VZ's alpha ~ 1 is already under modest pressure from LIGO and the Holometer, and a factor of about 3.5 would push harder.

**Caveats**
- Small regions (R <= 6 in 3D).
- Only free scalars; matter content mixes the ratio, which is a weighted average over species.
- Not yet checked whether this robustness is already known; literature check running.
- The step from C/S to alpha assumes the VZ framework with G induced entirely by these fields.

# Step 3: radial lattice check (radial.py), after the literature check
Srednicki radial discretisation (3+1D massless scalar, N = 120 radial sites, angular momentum summed to convergence), spheres of radius n = 10-30.

| n | 10 | 15 | 20 | 25 | 30 |
|---|---|---|---|---|---|
| C/S | 5.020 | 5.016 | 5.013 | 5.008 | 5.004 |

- Quadratic fits give S = 0.2945 n^2 and C = 1.466 n^2, so the area-coefficient ratio is 4.98.
- This reproduces 1807.07357 (about 5) and 2407.16028 (S coefficient 0.29).

**Correction to step 2.** C/S is NOT regulator-independent across lattice-type cutoffs. In 3+1D:

| cutoff | C/S |
|---|---|
| smooth heat kernel | 1 |
| full cubic lattices, three stencils | 3.5-3.8 (small regions, still drifting slightly with R) |
| radial-only lattice | 5.0 |

What survives:
- Within one family (full cubic stencils) the ratio is nearly fixed (about ±4%) while S itself changes by up to 1.9x. Literature check: no paper compares stencils; 1807.07357 calls the ratio scheme-dependent.
- Every sharp cutoff tried gives C/S well above 1, in the range 3.5-5.

**Reading (revised; see referee section).** If gravity is induced by free-field entanglement with a sharp cutoff, VZ-type jitter would be enhanced by a factor of roughly 3.5-5 over alpha = 1. The exact factor depends on the cutoff's structure, not just its size; only smooth or holographic cutoffs give 1. That makes the jitter strength a probe of the cutoff's type, but not a clean number.

# Referee check (referee/jitter/REPORT.md)
**Confirmed**
- The S and C formulas, checked against brute-force density matrices to 10 digits.
- Precision: the two eigenvalue methods agree to 4e-14, clipping does not bias C/S, and 40-digit runs agree.
- The 3D box: the infinite-volume result is within about 1%.
- 1+1D: on an infinite chain both slopes are 1/3 exactly. The earlier 0.322/0.325 were finite-chain effects, and C/S approaches 1 only logarithmically (0.94 at l = 2048).

**Corrections**
- **Like-for-like comparison.** Step 3 compared cubic finite-R totals (3.5-3.8) with a fitted radial area coefficient. Fitting area coefficients for the cubic stencils out to R = 10 gives about 3.8-4.0, with fits that are not fully stable. The radial ratio, with a converged l-sum (lmax = 4000 plus a tail), is 5.02, not 4.98. So the gap is about 3.8-4.0 (cubic) vs 5.0 (radial) vs 1 (heat kernel).
- **Step 2 superseded.** 'Nearly fixed' holds only within one hand-picked family of cubic stencils. The third 3D stencil is a softer 18-neighbour stencil, not 'face diagonals added'. The 2D 'IR-only' mass case has mR of about 1.6, so it is not IR-only, and it moves C/S by 3.5%, more than the regulator spread.
- **Why C/S depends on the regulator.** About half of C comes from weakly entangled modes (n < 0.01), and per mode C/S is about ln(1/n). That makes C/S a UV-tail quantity.
- **Reading, revised (major).** The mapping from C/S to the VZ alpha assumes the induced 1/4G equals the lattice area term of S. That identification (Susskind-Uglum, Jacobson) is established in heat-kernel regularisation, which is exactly where C/S = 1. Matter content, gauge edge and contact terms, xi R phi^2 couplings, graviton contributions and VZ's own O(1) factors could all move the result, and a factor of 3.5-5 is within the uncertainty of the current bounds. So:

> If 1/4G is identified with the lattice area term, the VZ amplitude scales by C/S (about 4-5 for sharp lattice cutoffs, 1 for heat-kernel or holographic ones). Whether that identification holds outside heat-kernel regularisation is open. 'Pushes harder on bounds' is withdrawn.
