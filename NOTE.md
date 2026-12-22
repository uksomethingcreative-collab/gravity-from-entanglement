# Lattice tests of entanglement equilibrium and the QNEC

Josh Butler, with calculations by Claude (Anthropic). Version 1.0, 20 December 2026. Revised after an independent referee check and an extended-precision rerun (`timeless/RESULTS.md`, `precision/RESULTS.md`, `referee/`), then extended with a 1D chain (`chain1d/`) and the branch rule (`branchwise/`).

## Summary

We tested one idea from Josh's book *The Breathing Whole*: that gravity is clocks disagreeing, and that space and gravity grow out of entanglement held in balance. Every positive result reproduces known physics, mainly Jacobson's entanglement equilibrium (arXiv:1505.04753), induced gravity and linearised general relativity. Nothing here explains *why* the balance holds. What the work does give is a checked, reproducible map of which readings of "balance" survive and which fail.

**Robust results** (exact, analytic, or not sensitive to numerical precision):
1. **Entanglement read directly as distance is not gravity.** In a lattice field, a lump of energy stretches mutual-information distance in the right direction, linearly and additively, but the effect falls as ~1/r⁴ in 3D and ~1/r² in 2D, not as 1/r.
2. **Gravity must track energy, not entanglement.** "Maximise entanglement" runs away: space can raise its own entanglement without limit by curving. "Conserve entanglement" fails: a classical lump (coherent state) changes no region's entanglement, exactly, so it would not gravitate. What can work is a balance of *modular energy*, meaning energy weighted by each region's own modular clock (Jacobson's rule).
3. **The balance is a constraint, not a settled state.** Letting space settle to minimise the field's zero-point energy (Sakharov induced gravity) gives gravity that is screened, with a range of 0.13 lattice spacings, because the vacuum-energy term dominates. This is the cosmological constant problem appearing inside the toy.
4. **The clock part of gravity needs the balance in every frame.** For a static weak field, balance only for regions at rest fixes the bending of space but leaves the clock part (g₀₀, what makes slow bodies fall) free. Balance for regions in every state of motion forces PPN γ = 1, as Cassini requires.
5. **BMV tabletop tests.** The gravitational phase equals each mass's own ticking rate times its gravitational clock lag. "Each branch keeps its own clock" predicts entanglement. The rival "one shared clock" versions are excluded or squeezed by data.

6. **On a 1D chain the local balance holds to 0.3–1%** for regions of 10–80 sites (free fermions, `chain1d/`). A classical-style wave with the same energy as a particle changes no region's entanglement, exactly, yet carries the same modular energy. So gravity tracks energy (Section 8).
7. **The balance has to be a law that holds in every branch.** The local balance cannot tell a particle in two places at once from one in an unknown place. Imposed on averages (Jacobson's semiclassical form), it predicts no BMV entanglement. It also fails Page–Geilker (1981) or, with collapse, allows faster-than-light signalling. Imposed as an operator constraint (the linearised Hamiltonian constraint quantised, i.e. standard perturbative quantum gravity), the balance gives each branch its own geometry. That reproduces the BMV phase, passes Page–Geilker and allows no signalling. This is known physics (JLMS, Harlow, the BMV literature) seen through Jacobson's flat-space balance; a referee check showed our attempt to *derive* the operator form from 'law' needs an extra premise (Section 9). Only experiments decide between this and "classical gravity plus noise" (Section 9).

**Approximate results** (limited by lattice size). Adding the balance rule to the toy makes a particle gravitate with roughly Newton's profile. This works only to the extent that the lattice's modular Hamiltonian is local, and on regions we can afford (radius ≤ 4) it is local only to within 8–30%, depending on the state. Earlier claims of "within a few per cent" were numerical artefacts and are withdrawn (Section 7).

## 1. Gravity-mediated entanglement (`bmv.py`)

Benchmark of Bose et al. (arXiv:1707.06050): m = 10⁻¹⁴ kg, Δx = 250 µm, closest approach 200 µm, τ = 2.5 s.
- Branch phases are up to 0.79 rad; the entangling phase is 0.31 rad; concurrence is 0.16.
- The clock lag between branches is about 9×10⁻³⁸ s, against a ticking rate mc²/h = 1.4×10³⁶ s⁻¹.
- The phase written as m c² Δτ/ħ equals the Newtonian form (the reading of Christodoulou and Rovelli, arXiv:1808.05842).

| Version | Prediction | Status (December 2026) |
|---|---|---|
| Each branch keeps its own clock | Entanglement | Untested; needs ~10⁹× the current mass-superposition record (~1.7×10⁵ Da, arXiv:2507.21211) |
| One shared clock, continuous (Oppenheim) | No entanglement, plus diffusion | Excluded by ~20 orders of magnitude (arXiv:2203.01982) |
| One shared clock, discrete jumps | No entanglement, plus jumps | Narrow window, tightened by ≥15 orders (arXiv:2403.08912) |
| Diósi–Penrose | Superpositions decay | Parameter-free version excluded (arXiv:2111.13490) |

A positive result would be consistent with "each branch keeps its own clock" but would not single it out (arXiv:1804.11315, 2206.00558).

## 2. Space from entanglement (`emergent.py`, `run3d.py`, `run2d_and_big3d.py`)

Free massless scalar on a cubic lattice; emergent bond length d = −log(I/I_ref) from nearest-neighbour mutual information (arXiv:1606.08444); a local defect plays the energy.

| Gravity's signature | Toy |
|---|---|
| Energy stretches nearby space | yes |
| Proportional to the energy | yes (ratio 1.96–1.98 when the energy is doubled) |
| Two sources add | yes (ratio 1.000) |
| Long range, 1/r in 3D | **no**: ~1/r⁴ in 3D (outer local slopes −3.7, −4.2), ~1/r² in 2D (−1.9) |

Reason: entanglement is built from field correlations (∝ 1/r^(d−1)), and a local change enters squared.

## 3. Which balance? (`rules.py`, `rule_b.py`, `clocks.py`)

| Reading | Result |
|---|---|
| A. Maximise total entanglement | Fails. δA at fixed volume = (8π/15) R⁴ ∇²ψ, so space raises its own entanglement without limit by curving. |
| B. Conserve entanglement | Fails. A coherent state changes no region's entanglement (exact), so classical bodies would not gravitate. |
| C. Balance of modular energy, δA/4G = −2π δ⟨K⟩ | A particle and a classical lump of equal energy give the same δ⟨K⟩ and so the same gravity. This is Jacobson's rule. |

**Clocks.** Linearised static metric (sympy): G₀₀ = 2∇²Ψ, G_xx = (∂_y² + ∂_z²)(Φ − Ψ), G_xy = −∂_x∂_y(Φ − Ψ).
- Balance at rest only fixes Ψ.
- Balance in every frame also gives G_ij = 0 for static dust, so Φ = Ψ and γ = 1 (Cassini: γ − 1 = (2.1 ± 2.3)×10⁻⁵).
- This step is linearised GR plus Jacobson's all-frames argument. The toy did not derive it.

## 4. The balance rule in the toy (`equilibrium.py`, `equilibrium_profile.py`)

With a *local* modular Hamiltonian, the rule is Poisson's equation. Analytically, for a point energy E, the conformal factor is ψ = GE/r.

The analytic step was confirmed by the referee: δA|_V = ∫ 2β ∇²ψ dV, and for ψ = a/|x−c|, δA|_V = −4πa(R² − d²)/R.

The non-trivial input is locality on the lattice. Exact values, with the improved energy density and a particle at the ball's centre:

| Region radius | Massless | m² = 0.25 |
|---|---|---|
| 2 | ~1.2 | 1.24 (small box) |
| 3 | 1.01–1.07 | 1.14 (small box) |
| 4 (45-digit arithmetic, 16³ box) | 1.08 | 1.12 |

For smoother particles at radius 4 (massless), the ratio grows: 1.14 for σ = 1 and 1.29 for σ = 2 (`precision/`).

Taking space's own entanglement to be the field's vacuum entanglement (induced gravity) gives an area-law coefficient η ≈ 0.029 per unit area and G ≈ 8–9 lattice units. Heavier fields contribute less: η falls to 0.017 at m = 1, so G = 14.6 there.

## 5. Settling to minimum energy (`settling/stiffness.py`)

Space's shape is free, and its only cost is the field's own zero-point energy. The second variation per site for ripples of wavenumber k is a + b k², with a = 2.42 and b = 0.043. So flat space is stable, but the induced gravity is screened, with a range √(b/a) = 0.13 lattice spacings. The vacuum-energy term dominates.

## 6. A timeless whole: global vs local balance (`timeless/`)

**Test 1.** With one balance for the whole box, the response to a lump is a featureless parabola, with no local pull. With balances for regions centred on every site, Poisson's equation is recovered exactly. The referee's corrections:
- The family used radii 6 *and* 7.
- Exact recovery is the invertibility of a noiseless square system on a finite box (condition numbers 10⁵–10⁶).
- In infinite space a single radius is not invertible: the kernel's Fourier transform is ∝ j₂(kR), which has zeros.
- The global case is close to automatic.

Reading this as evidence that every place keeps its own clock (many-fingered time) is interpretation, not a result.

**Test 2.** Here δ⟨K_B⟩ is computed from the field for regions of radius 2–4 centred on every site of 14³ and 18³ boxes.

*(a) A particle.* It gravitates with roughly the box's own Newton profile out to r = 8:
- best-fit strength 1.09–1.17 × Newton, with point-by-point ripples of ~20%;
- against same-box Newton at 14³, the point-by-point ratios are 1.17, 1.12, 1.51, 0.75 and 0.78;
- the least-squares balance residual is 15%;
- the radius-4 inputs were under-counted by 6–10% in double precision (Section 7).

*(b) A shift of the vacuum.* This is dominated by an area-law change, i.e. a shift of the induced G. The "does not gravitate" outcome is largely built in: δ⟨K⟩ measures energy with the old Hamiltonian, and a shifted vacuum's old-H energy is zero at first order. This is consistent with the known result that thermodynamic and entanglement-equilibrium derivations give unimodular gravity (Alonso-Serrano & Liška, arXiv:2008.04805, 2112.06301). The cosmological constant becomes a free integration constant; its value is not explained.

## 7. Independent check and precision (`referee/`, `precision/`)

**The referee confirmed:**
- the area formula and its point-source case;
- the −2G factor and ψ = GM/r;
- the Gaussian modular-Hamiltonian construction;
- the first law (δ⟨K⟩ = δS to four digits for vacuum shifts).

**The referee found:**
- a mislabelled family in test 1;
- the wrong comparison baseline in test 2(a);
- the built-in nature of 2(b);
- an overstated novelty claim;
- a precision problem: in regions of radius ≥ 3 the particle's δ⟨K⟩ is dominated by modes within 10⁻¹³–10⁻¹⁷ of purity.

**Extended-precision rerun (30–45 digits, from the lattice's exact sine modes):**
- Radius ≤ 3: double precision was accurate.
- Radius 4: double precision under-reported δ⟨K⟩ by 6–10%. The true local ratios are 1.08 (massless) and 1.12 (m² = 0.25); earlier values near 1.02 were artefacts.
- The excess grows for smoother particles, so it is not a lattice-scale-particle effect. Most likely it is slow convergence of the lattice modular Hamiltonian to the Bisognano–Wichmann form near the region's edge.
- Larger regions are beyond exact computation here. In the continuum, for conformal fields, the local form is a theorem.

## 8. A 1D chain (`chain1d/`)
- The massless boson chain has a zero-mode problem, so a half-filled free-fermion chain (a c = 1 conformal field, Fermi velocity 2) is used instead.
- Exact δ⟨K⟩ against the local (Bisognano–Wichmann) prediction gives ratios of 1.003–1.011 for R = 10–80. At larger R the result collapses, which is the precision limit flagged by the weight on near-pure modes. This confirms that the 3D toy's 8–30% gap came from small regions.
- **Case 1.** A particle and a local phase-twist "density wave" with the same energy both satisfy the local balance to 0.3%, but the wave leaves every region's entropy exactly unchanged.
- **Case 2.** A particle superposed between two distant regions and a 50/50 mixture have identical local balances (to 2×10⁻⁴, packet tails). Their A–B mutual information differs: 1.34 ≈ 2 ln 2 for the superposition, against at most ln 2 for the mixture.

## 9. The branch rule (`branchwise/`; details in `branchwise/RESULTS.md` and `DERIVATION.md`)
- **BMV.** Balance imposed per branch gives the entangling phase to 2% (lattice). Balance on averages gives exactly 0.
- **Which side splits.** Modular energy splits linearly across branches (to 8×10⁻⁴), while entropy carries an extra 0.67 ≈ ln 2 of "which branch" entanglement. So Jacobson's first-order entropy form cannot be imposed state by state; Harlow's version, which includes the Shannon term, can.
- **Law ⇒ operator (weaker than first claimed).** The polarisation identity turns 'the balance holds in expectation for every state of V' into P_V C P_V = 0, not C|ψ⟩ = 0, and the result depends on the choice of V: the averaged-geometry state also passes if V is just its own span. Branch-correlated geometry follows only with an extra premise: every matter configuration has an allowed balanced state (with C diagonal). With that premise stated, the step is a re-expression of standard linearised canonical quantum gravity, not a derivation of it. (Referee, `referee/v11/REPORT.md`.)
- **Law against tendency:**

  | | Law | Tendency (averages) |
  |---|---|---|
  | BMV | entanglement | none |
  | Page–Geilker | passes | fails without collapse |
  | Signalling | none | with collapse, Bob reads Alice's choice 70% per run |
  | Escape route | — | classical gravity plus noise (Diósi–Penrose, Oppenheim) |

- **What is known.**
  - The operator relation (JLMS 1512.06431; Harlow 1607.03901), where K is linear and S picks up a Shannon term across area sectors.
  - Gravitational dressing (Donnelly–Giddings 1607.01025).
  - The BMV phase from superposed geometries (Christodoulou–Rovelli 1808.05842; Belenchia et al. 1807.07015).
  - Semiclassical models give none (Struyve 2510.20991).
  - At weak field the law version is ordinary perturbative quantum gravity.
- **Possibly new (modest).** A flat-space framing that sets Jacobson's equilibrium on expectation values against its operator form, and compares the two on BMV and Page–Geilker. No paper found, but the search was not exhaustive. The illustrative scripts (`law_vs_tendency.py`, `law_implies_branches.py`) build their key outcomes in; they illustrate, not test.


## QNEC work (after v1.0) -- IN PROGRESS, not refereed as a whole
Lattice tests of the 1+1D quantum null energy condition (QNEC), 2 pi <T_kk> >= S'' + (6/c)(S')^2. Each folder has its own RESULTS/referee notes.
- `qnec/` : free-fermion ring, moving wave packet. The bound holds for single-particle states, with a large gap; claims about the tails and 'violations' were withdrawn after the referee check.
- `qnec/analytic/` : chiral thermal state, R = 1 + (7 pi^2/30) kappa T^2 (exact; verified). The 'lattice violation' framing is WITHDRAWN: the result depends on the lattice definition of T_kk (it vanishes with the crystal-momentum definition), and a Lorentz-invariant theory shows the same effect. Textbook Sommerfeld physics.
- `qnec/kick/` : smooth 'kick' states (CFT-saturating) on free and interacting (XXZ, TeNPy) chains, run under a pre-registered plan.
  R -> 1 as the kick widens for every interaction strength tested. No interaction effect is resolved; this is a null result (scan/SUMMARY.md).
- `qnec/kick/estimator/`, `qnec/kick/step2/` : a better estimator, and a matched interacting-minus-free comparison that aims to bound any interaction effect. Ongoing; the null check is being debugged (see step2/NOTES.md).
- Novelty: a keyword search (referee/citation_search/REPORT.md) found no lattice or spin-chain QNEC numerics. Kibe & Roy 2503.17448 list spin-chain tests as future work. An INSPIRE citation-graph scan (497 papers citing the key QNEC references, 22 Dec 2026) also found no lattice or spin-chain QNEC test; closest: 2611.17645 (entanglement-to-stress on the Ising chain) and 1802.02584 (conjectured QNEC saturation in interacting theories). No novelty is claimed until the work is complete. To cite: Wall 1701.03196; Bousso et al. 1506.02669; Balakrishnan et al. 1706.09432; Malik 1910.07594; Kibe & Roy 2503.17448; Fliss & Rolph 2510.26247; Mezei & Virrueta 1909.00919; Leichenauer et al. 1802.02584; Kim, Park & Yoo 2611.17645.

## Literature context

- **Entanglement equilibrium:** Jacobson 1505.04753.
- **First law ⇔ linearised constraints:** Faulkner, Guica, Hartman, Myers, Van Raamsdonk, 1312.7856.
- **Weak-field Einstein from Hilbert-space entanglement:** Cao & Carroll, 1712.02803.
- **Unimodular gravity from thermodynamics and entanglement:** Alonso-Serrano & Liška, 2008.04805 and 2112.06301.
- **Critiques of the unimodular solution to the cosmological constant problem:** Padilla & Saltas, 1409.3573; Carballo-Rubio, Garay & García-Moreno, 2207.08499.
- **Non-conformal fields:** Casini, Galante & Myers, 1601.00528; Speranza, 1602.01380.
- **Global constraint with internal clocks:** Singh & Friedrich, 2304.01263.
- **Operator area / modular Hamiltonian:** Jafferis, Lewkowycz, Maldacena & Suh, 1512.06431; Harlow, 1607.03901.
- **Semiclassical gravity tests and BMV:** Page & Geilker, PRL 47, 979 (1981); Bose et al., 1707.06050; Marletto & Vedral, 1707.06036; Struyve, 2510.20991; Oppenheim et al., 2203.01982; Kent, 2010.11811 and 2405.20506.

At most, an explicit free-lattice illustration might be new. We found no identical paper, but the search was not exhaustive.

## Open questions

- Why does the balance hold? Even as a law, it is posited, not explained.
- **Strong gravity.** Do branch-wise geometries differ from perturbative quantum gravity when the branches' geometries are very different?
- **Flat space.** A proper area operator, and a statement of JLMS there.
- **Experiments.** BMV entanglement (supports the law) or unexplained gravitational noise / diffusion (supports classical gravity plus noise).

## Reproducing

Python 3 with numpy, scipy, sympy and mpmath. Each script runs on its own, and outputs are in the `*_output.txt` files and the `RESULTS.md` files. The extended-precision radius-4 runs take about 18 minutes each.
