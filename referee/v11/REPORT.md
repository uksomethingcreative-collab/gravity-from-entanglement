# Referee report on v1.1 (v11/) and the branchwise inputs, 20 Dec 2026

Check scripts in this folder: `check_mode.py` (driven-mode formula), `check_ramps.py` (hold time, ramp shape, box size, continuum), `check_polarisation.py` (law => constraint argument). Nothing outside referee/v11/ was edited.

Verdict key: OK = correct; OVER = correct but overstated; WRONG; TRIVIAL = built in by construction.

## A. branch_split_when.py

1. **Static overlap formula: OK.** A linear source g*rho*phi shifts each mode to a coherent state with alpha_k = g rho_k / sqrt(2 w^3). So |<L|R>| = exp(-(1/2) sum |dalpha|^2) = exp(-(g^2/4) sum |drho_k|^2 / w^3). With g^2 = 4 pi G the static interaction is -G m1 m2 / r, which is Newton's. D = pi (m/m_P)^2 S, where m_P is the non-reduced Planck mass (21.8 ug); the units are right. `check_mode.py` confirms the dynamic version exactly for single modes.
2. **Continuum coefficient 1/pi^2: OK.** Averaging over angles gives S = (1/pi^2) * integral dk/k (1 - sin kd/kd), so S grows like (1/pi^2) ln(d/a), and therefore D ~ (m/m_P)^2 ln(d/a)/pi. The lattice slope of 0.096 agrees. This is standard, as RESULTS already says. *Minor:* the result depends on the UV cutoff a through the log, and a is the mass size only up to an O(1) factor.
3. **D_dyn = sum w_k |I_k|^2: OK** (verified to 6 digits by direct ODE integration).
4. **'Fast ramp gives ~2 D_static': OK, but TRIVIAL and not robust in the second digit.** In the sudden limit the ratio is the w_k-weighted average of |1 - e^{iwT}|^2 = 2 - 2cos(wT). The 2 just means that each sudden jump radiates one full static dressing difference, and the two jumps add incoherently. On the L=64 lattice the ratio swings with hold time: 1.92 (T=2), 2.22 (T=8), 1.96 (T=200), 2.10 (T=400), 1.87 (T=1000). The reason is that the 1/w^3 weights are dominated by a few low box modes, so the cos term never averages out. The 2 holds only as a T >> d, infinite-volume limit; for T below about d the two jumps partly cancel. **Severity: minor.** Drop 'factor 2' as a possibly-new result. It is the textbook bremsstrahlung/memory statement applied twice.
5. **'Branches split for good only when the difference is radiated' (Reading): OVER, major.** Any other system that responds to the field difference also records which branch: the second BMV bead, the lab, or the probe clock A in branch_clocks.py. That is a permanent split unless that system is also recombined, as in Belenchia et al. 1905.04496, which RESULTS itself cites. The file contradicts its own clock section. Rephrase as: 'irreversible unless every system that felt the difference is coherently undone; for the free field alone, irreversibility comes from radiation (or horizons).'
6. **'In BMV the law predicts coherence survives': OVER, minor.** Under the law BMV produces *entanglement* between the beads, so each bead's own visibility drops. The field-only decoherence is negligible. Say that.
7. **D_static as 'how different the geometries are': OVER, minor.** For real gravity the Newtonian part is constrained, as the existing caveat says. The overlap of a free scalar's states is not an invariant measure of 'geometry distinguishability'. Keep the caveat, but tone down the 'Planck mass threshold' headline (Belenchia et al. already state the threshold).
8. **Diosi-Penrose contrast: OK** as a qualitative statement. 'Experiments could separate them' is fine; DP's parameter-free version is already excluded (literature section).

## B. recoil.py

9. **Dipole tail -3.5: WRONG as a physical exponent; it is a box artefact. Major for that row.** The lowest box mode with k_x ≠ 0 has k ≈ 0.098, so for tau ≥ 64 every mode has k*tau >> 1. The result then just samples the ramp's Fourier tail, |J|^2 ~ (w tau)^-4. `check_ramps.py` shows:
   - continuum (Gaussian UV cutoff, hold averaged): dipole slope **-2.0** for both sin^2 and sin^4 ramps;
   - lattice: -4.3 (L=64) and -4.0 (L=128) for sin^2; **-11.5** (L=64) and -3.6 (L=128) for sin^4.
   The exponent depends on the ramp shape and the box size, so it measures neither. The existing caveat is too gentle: say plainly that the lattice dipole exponent is unreliable and that the continuum gives (d/c tau)^2.
10. **Quadrupole tail -4.0 'consistent with Belenchia': right answer, but partly by coincidence. Minor.** In the continuum, sin^4 gives -4.0. sin^2 gives about -3.8, because its kink in s'' adds a log: the integral of k^3 |J|^2 diverges logarithmically when |J|^2 ~ x^-4. On the lattice the box mechanism from item 9 also produces about -4 whatever the multipole is, so the L=64 number on its own cannot confirm the physics. Replace it with the continuum integral, or at least report the ramp-shape test.
11. **'Recoil cuts the permanent part by 10-40x': OVER, minor.** The suppression grows like (tau/d)^2. In the continuum it is about 8x at tau=16 and about 1000x at tau=256. The 10-40x is specific to the box and window.
12. Hold H = 400 is much longer than the box light-crossing time of 64 (the box is periodic). Radiation wraps around the box and the |1-e^{iwT}|^2 factor fluctuates mode by mode. This is the same problem as item 4 and adds noise to the fits.

## C. branch_clocks.py

13. **The Page-Wootters construction is TRIVIAL. Major for how it is presented.** The 'physical states' are written down by hand (energy level k ↔ -E_b), and the assert that checks them is a tautology. The conditional state is exactly e^{-iH_S t}psi, which is the Page-Wootters theorem. The visibilities are |cos(w dPhi t/2)| for a two-level clock, so 'simulation = prediction to 4 digits' is an identity, not a test. 'Time is well defined in every branch' is an *input*. The tendency line ('visibility stays 1') is printed text, not computed.
14. **Probe clock A as a discriminator: OK against no-collapse mean-field gravity, OVER otherwise. Major.**
   - Semiclassically A sits in the averaged Phi and ticks at the same rate in both branches, so there is no which-branch record. That part is correct.
   - But no-collapse mean-field gravity is already ruled out by Page-Geilker (T2). Tendency-with-noise models (DP, Oppenheim) also reduce B's visibility, through decoherence.
   - The real discriminator is the *oscillation and revival* of the visibility (visible at t = 0.2) or A-B correlations or an entanglement witness, not visibility loss alone.
15. **'Distinct from BMV': WRONG framing. Major.** It is the same mechanism, a branch-dependent interaction energy (1+Phi_B)E_A, with A's internal energy taking the place of the second bead's position superposition. RESULTS half-admits this ('the BMV effect seen through a clock'). It is also **already published**: Castro-Ruiz, Giacomini & Brukner, 'Entanglement of quantum clocks through gravity', PNAS 2017, arXiv:1507.01955. Withdraw it from 'possibly new' and cite that paper. Practically, the effect is smaller than BMV's by roughly hbar*w/(m_A c^2).
16. **'B's own clock = Zych effect, not a discriminator': OK** (the external potential differs either way).
17. **'Penrose's which-time objection' resolved: OVER, minor-major.** The toy has a fixed background, a fixed Newtonian Phi per branch, and a shared asymptotic clock at Phi = 0. Those supply exactly the identification of time between branches that Penrose says is missing. So the toy assumes the resolution rather than showing it. Say 'consistent with the relational (QRF) line of work', which the literature section already does.

## D. branchwise/law_vs_tendency.py, law_implies_branches.py, DERIVATION.md

18. **law_vs_tendency.py T1/T2: TRIVIAL (printed text).** T3 'law: total variation 0 exactly' is TRIVIAL in the strongest sense: `law_Z` and `law_X` are the same expression typed twice. The tendency+collapse signalling (TV 0.39, 70%) is correct for instantaneous collapse plus mean-field, but the numbers depend only on the chosen kicks JL and JR. It is the known Gisin/Polchinski argument applied to Schrodinger-Newton (e.g. Bahrami, Grossardt et al. 1408.3735). It also assumes Bob's probe reads B before B decoheres. **Minor**, but the RESULTS table should mark T1-T3 as analytic arguments, not simulations.
19. **The polarisation identity is OK, but the inference after it is WRONG as stated. Major.** <psi|C|psi> = 0 for all psi in V gives P C P = 0, which is a weak, Gupta-Bleuler-type condition, **not** C|psi> = 0. Counterexample: C = sigma_x, V = span{|0>}. DERIVATION's chain 'law => operator identity => Gauss-law constraint C|Psi> = 0' needs extra input: C diagonal or semidefinite on V, or V invariant under C.
20. **Circularity in the choice of V: major.**
   - The toy's V is ker C by construction, so 'max |<C>| = 0 over 1000 random states' is TRIVIAL.
   - The tendency state also satisfies 'the law' if V = span{tendency state} (`check_polarisation.py`). It fails only once V is required to contain |1>|a_mean> and |2>|a_mean> separately.
   - So the work is done by the assumption that every matter branch, paired with any geometry, is an allowed state. That assumption should be stated as a premise. It is essentially the tensor-product / no-superselection assumption.
   - What survives is a modest, sound point: if C is diagonal and V contains a balanced state for every matter configuration, then V's states are matter-geometry correlated.
21. **Branches defined by the modular constraint: minor.** With C = A/4G + K - c imposed strongly, the area is correlated with K *eigenvalues*, not with position branches. K is not diagonal in particle position, so each position branch is paired with a superposition of areas (`check_polarisation.py` item 3). Step 2's 'A|g_i> fixed by branch i's own balance' holds only on average. The local linearised constraint (operator Poisson equation, diagonal in matter position) is what actually gives per-branch Newtonian geometry. Use that, as branch_bmv.py effectively does.
22. **'The entropy form cannot be a law': OVER, minor.** Harlow's (1607.03901) RT/FLM formula holds for every state in the code subspace, including superpositions of area sectors, once S includes the Shannon term. The fair claim is narrower: *Jacobson's first-order* dS form is not linear, and the ln 2 is a beyond-first-order term.
23. **'Derived, not posited': OVER, minor.** DERIVATION's own literature hedge says this is the Dirac quantisation of the linearised Hamiltonian constraint. The 'law' premise (V contains all branches, item 20) replaces the promotion assumption; it does not remove assumptions. Keep the honest hedges. Soften 'derived'.

## E. Things to withdraw or soften (summary)
- Withdraw from 'possibly new':
  - the factor 2 (item 4);
  - the probe-clock discriminator (item 15, Castro-Ruiz et al. 2017).
- Replace the lattice dipole exponent with the continuum -2 (item 9), and qualify the quadrupole -4 (item 10).
- Rephrase 'split only via radiation or horizons' (item 5) and 'BMV coherence survives' (item 6).
- Mark branch_clocks.py and law_vs_tendency.py as illustrations of analytic identities, not tests (items 13, 18).
- Fix the logic chain in DERIVATION Step 3: polarisation gives PCP = 0, not C|psi> = 0, and the choice of V carries the physics (items 19-21).
