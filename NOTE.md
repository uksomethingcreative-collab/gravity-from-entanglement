# Gravity from entanglement: three tests of a "breathing whole" picture

Josh Butler, with calculations by Claude (Anthropic). Working note, 18 December 2026.

## Summary

We tested one idea from Josh's book *The Breathing Whole*: that gravity is clocks disagreeing, and that space and gravity grow out of entanglement held in balance. Three routes, each checked against data or exact calculation:

1. **Tabletop entanglement (BMV) experiments.** The gravitational phase between two masses in superposition is exactly each mass's own ticking (mc²/ħ ≈ 10³⁶ s⁻¹ for 10⁻¹⁴ kg) multiplied by its gravitational clock lag (≈10⁻³⁷ s). The picture must choose: each branch keeps its own clock (predicts entanglement, same as standard quantum gravity), or the whole keeps one time (no entanglement, but the classical-gravity versions are excluded or squeezed by data). Josh chose "each branch keeps its own clock".
2. **A lattice toy of space from entanglement.** Distance defined by mutual information. A lump of energy stretches this space in the right direction, linearly and additively, but the effect falls as ~1/r⁴, not gravity's 1/r. Adding the *balance rule* (entanglement equilibrium, Jacobson 2015) gives 1/r with the right strength, because the toy's modular Hamiltonian is local to a few per cent.
3. **Which balance?** "Maximise entanglement" runs away. "Conserve entanglement" would make classical bodies weightless. What works is a balance of *modular energy*: energy timed by each region's own modular clock. It gives the clock part of gravity (what makes things fall) with PPN γ = 1 only if the balance holds for every moving observer, i.e. no shared time of the whole. Space's own entanglement can play the balancing partner for heavy matter and for shifts of the vacuum, at the toy's precision.

**What is and isn't new.** Every positive result reproduces known physics (Jacobson's entanglement equilibrium, induced gravity, linearised GR) in an explicit numerical toy. Nothing here derives *why* the balance holds. That remains open, and it is the target of the next step (a model in which space and matter settle into balance by themselves).

## 1. Gravity-mediated entanglement (`bmv.py`)

Benchmark of Bose et al. (arXiv:1707.06050): m = 10⁻¹⁴ kg, Δx = 250 µm, closest approach 200 µm, τ = 2.5 s.

| Quantity | Value |
|---|---|
| Largest branch phase G m² τ/(ħ r) | 0.79 rad |
| Entangling phase | 0.31 rad |
| Concurrence (branch-sourced clocks) | 0.16 |
| Clock lag between branches | ≈9×10⁻³⁸ s |
| Bead ticking rate mc²/h | 1.4×10³⁶ s⁻¹ |

The phase written as m c² Δτ/ħ is identical to the Newtonian form (the reading of Christodoulou and Rovelli, arXiv:1808.05842).

| Version of the picture | Prediction | Status (December 2026) |
|---|---|---|
| Each branch keeps its own clock | Entanglement | Untested; needs ~10⁹× the current mass-superposition record (~1.7×10⁵ Da, arXiv:2507.21211) |
| One shared clock, continuous (Oppenheim) | No entanglement plus diffusion | Excluded by ~20 orders of magnitude (arXiv:2203.01982) |
| One shared clock, discrete jumps | No entanglement plus jumps | A narrow window survives; tightened by ≥15 orders (arXiv:2403.08912) |
| Diósi–Penrose collapse | Superpositions decay | Parameter-free version excluded (arXiv:2111.13490) |

A positive result would be consistent with the chosen version but would not single it out (arXiv:1804.11315, 2206.00558).

## 2. Space from entanglement (`emergent.py`, `run3d.py`, `run2d_and_big3d.py`)

Free massless scalar on a cubic lattice with fixed edges; emergent bond length d = −log(I/I_ref) from nearest-neighbour mutual information (Cao, Carroll, Michalakis, arXiv:1606.08444); a local defect as the energy.

| Gravity's signature | Toy |
|---|---|
| Energy stretches nearby space | Yes |
| Proportional to the energy | Yes (ratio 1.96–1.98 when doubled) |
| Two sources add | Yes (ratio 1.000) |
| Long range, 1/r in 3D | No: ~1/r⁴ in 3D (outer local slopes −3.7, −4.2), ~1/r² in 2D (−1.9) |

Reason: entanglement is built from field correlations (∝ 1/r^(d−1)); a local change enters squared.

## 3. Adding the balance rule (`equilibrium.py`, `equilibrium_profile.py`)

Rule: in every ball, space's own entanglement (area term, coefficient 1/4G) changes to cancel the change in matter's, at fixed volume. With a local modular Hamiltonian this is Poisson's equation; analytically, for a point energy E, the conformal factor is ψ = GE/r.

The non-trivial input, the locality of the lattice's modular Hamiltonian, was tested with a one-particle excitation (98% of its energy within one site): exact δS_B = δ⟨K_B⟩ against the local prediction 2π Σ β δε gives a ratio of 1.005–1.08 for balls of radius 3–4 and about 1.2 for radius 2. The resulting profile in an 81³ box gives ψ·r/E = 1.06, 1.04, 0.97, 0.94 at r = 1–4, with local slopes from −1.03 to −1.2 (`equilibrium_bigbox_output.txt`). Taking space's own entanglement to be the field's vacuum entanglement gives an area-law coefficient η = 0.029–0.030 per unit area, so the induced G is about 8–9 lattice units.

## 4. Which balance works? (`rules.py`, `rule_b.py`, `clocks.py`)

| Reading | Result |
|---|---|
| A. Maximise total entanglement | Fails: δA at fixed volume = (8π/15) R⁴ ∇²ψ, so space can raise its own entanglement without limit by curving |
| B. Conserve entanglement | Fails: a classical lump (coherent state) changes no region's entanglement, so it would not gravitate |
| C. Balance of modular energy | Works: a particle and a classical lump of equal energy give the same δ⟨K⟩ (22.12 vs 22.13 at R = 3) and the same gravity |

**Clocks.** For the linearised static metric, G₀₀ = 2∇²Ψ, G_xx = (∂_y² + ∂_z²)(Φ − Ψ) and G_xy = −∂_x∂_y(Φ − Ψ). A balance imposed only on regions at rest fixes Ψ (the bending of space) and leaves Φ, the part that makes slow bodies fall, undetermined. A balance for regions in every state of motion forces Φ = Ψ, i.e. γ = 1 (Cassini: γ − 1 = (2.1 ± 2.3)×10⁻⁵). The lattice's own Lorentz symmetry at the sizes used is good to 3–5% (`lorentz_check.txt`). This step is linearised GR plus Jacobson's all-frames argument, not something the toy derived.

## 5. Is space's own entanglement a viable partner? (`massive.py`, `massive_offset.py`, `improved.py`, `vacuum_shift.py`)

**Heavy matter.** Locality ratio with the conformally improved energy density, balls of radius 4:

| Field mass (Compton length) | Particle at centre | 1 site off | 2 sites off |
|---|---|---|---|
| 0 (∞) | 1.017 | 1.004 | 0.998 |
| 0.5 (2) | 1.033 | 1.039 | 1.025 |
| 1.0 (1) | 1.015 | 1.043 | 1.053 |

Heavy fields add only 2–5% non-locality up to mR = 4. Space's own entanglement weakens with mass: η = 0.0287 → 0.0171 and the induced G rises from 8.7 to 14.6 lattice units, so light fields set G.

**Shifting the vacuum** (the obstacle raised in arXiv:1601.00528 and 1602.01380). For dS_ball/dm²:
- an area term alone fits within 2.4–3.0% rms;
- the R⁴ (cosmological-constant-like) term is negligible;
- the area coefficient matches the directly measured η(m).

So a vacuum shift moves the induced G and does not break the balance. A continuum R² log R piece cannot be excluded: at most ~10% of the area term over R = 1.7–4.5. In the real world the shift is unobservable (d ln G/d ln m² ~ (m/cutoff)²).

## Open problem and next step

Why does the balance hold? Jacobson assumes it; holography derives it only for AdS (arXiv:1312.7856, 1705.03026); recent work makes it consistent but still assumes GR (arXiv:2306.01837). Josh's candidate is that "the whole settles back towards balance": space and matter sectors trade energy until balanced. Testing that needs an interacting, thermalising model, which the Gaussian toy is not. That is the next build.

## Reproducing

Python 3 with numpy, scipy and sympy. Each script runs on its own and writes the numbers above, mostly in 0.5–5 minutes on two cores (`run2d_and_big3d.py` takes about 7). Outputs are in the `*_output.txt` files.
