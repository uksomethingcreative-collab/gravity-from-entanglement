# Timeless whole, test 1: one global balance vs balance everywhere (global_vs_local.py)

Balance for a ball B: sum_{i in B} beta_B(i) (lap psi + 4 pi G rho)_i = 0 (entanglement equilibrium, weighted by the region's own
modular clock beta_B). Point energy at the centre of a 15^3 Dirichlet box, G = 1. Space takes its smoothest shape consistent with the
balances imposed.

| Balances imposed | psi(r)/psi_Newton(r), r = 1..6 | Local slopes near the mass |
|---|---|---|
| One, for the whole box | 0.20, 0.42, 0.68, 0.91, 1.06, 0.97 | -0.09, -0.29 (flat: no local gravity) |
| Balls of radius 6 centred on every site (6750 balances) | 1.00 at every r | identical to Newton |

- One global balance fixes only the total. The response to a lump is smeared across the whole space: near the mass the profile is
  flat (20% of Newton at r = 1, slope ~0), so there is no local pull.
- Balance in regions centred everywhere, even when every region is large (radius 6, nearly half the box), reproduces Newton
  exactly. Overlapping regions at every position pin down the field at every point (the weighted averages can be inverted).
- So what gravity needs is not tiny regions but balance at every location: each place keeping its own books. That is the local
  Hamiltonian constraint, which in GR comes from every place being free to set its own clock (many-fingered time).
- Consistent with the earlier choices: "each bead keeps its own clock" (option 1) and "no shared time of the whole" (gamma = 1).
  A single Page-Wootters clock for the whole gives a single constraint and, here, no local gravity.

# Test 2: the full model, balance at every location, matter side computed exactly (full_model.py)

14^3 Dirichlet lattice, field mass m^2 = 0.25. For every site and radius 2, 3 and 4 (8232 regions): balance
sum_B beta_B lap(psi) = -2G delta<K_B>, with delta<K_B> = delta S_B taken from the field's exact modular Hamiltonian
(nothing typed in by hand). Geometry fitted with a light smoothness penalty; results are stable over 1e-4 to 1e-2.

| Input | Result |
|---|---|
| (a) one-particle excitation, E = 2.288 | psi r/(G E) = 1.11, 0.93, 1.01 at r = 1, 2, 3 (Newton = 1); falls to 0.39, 0.30 at r = 4, 5 (box walls at r = 7) |
| (b) vacuum shift (m^2 changed everywhere) | delta S = area-law part (d eta = -0.0131 per unit area per unit dm^2, absorbed as a shift of G) + remainder (3.4% rms of the area part, lattice-level noise). The remainder's pull is 2.6e-3 of what the vacuum energy would give if it gravitated like ordinary energy (psi 0.04-0.06 against 9-17) |

Reading: in one model, entanglement balance at every location makes a particle gravitate with Newton's strength (within ~10%
near it) while the vacuum energy mostly just shifts G and otherwise does not gravitate (0.3% of the naive pull, at the noise
level). Compare the settling model, where vacuum energy screened gravity completely.

Limits and status:
- Small box: Newton is recovered only for r <= 3; first order; spatial conformal factor only. The clock part rests on the
  all-frames argument (notes/option3_step1.md), not on this lattice.
- The cosmological constant is not explained. As in unimodular gravity it becomes a free integration constant: vacuum energy
  drops out, but "why this value" remains (Padilla & Saltas 1409.3573; Carballo-Rubio et al. 2207.08499).
- The ingredients are known (first law <=> linearised constraints, 1312.7856; Lambda as an integration constant, 1404.2284,
  2008.04805). We did not find them combined before in one explicit model where local balance gives Newton and vacuum energy
  decouples; the literature check was not exhaustive.

## Test 2 on a bigger grid (full_model_big.py, 18^3 = 5832 sites, 17496 regions of radius 2-4)
- (a) Particle: the profile follows the box's own Newton profile out to r = 8 (psi r/(G E) falls from ~1.05 to ~0.14 against Newton's
  0.99 to 0.16). Best-fit overall strength 1.09-1.17 x Newton (smoothness weight 1e-2 to 1e-4), with point-by-point ripples of 18-23%.
  The ~10-15% excess matches the matter side's own first-law excess on the lattice (delta<K> above the local prediction by 2-20% for
  regions of radius 2-4); the ripples come from un-blurring those lattice imperfections.
- (b) Vacuum shift: area part d eta = -0.0134 (G shift); remainder 3.9% rms of the area part; its pull is 1.7e-3 of what the vacuum
  energy would give if it gravitated (2.6e-3 on the 14^3 grid), independent of the smoothness weight.

# Independent referee check (2026-12-20) and corrections — referee scripts in referee/
Confirmed: the area formula delta A|_V = Int 2 beta lap psi dV (and the point-source case), the -2G factor, psi = GM/r for isotropic
Schwarzschild, the Gaussian modular-Hamiltonian construction, the first law (delta<K> = delta S to 4 digits for vacuum shifts).

Corrections (these override the readings above):
1. Test 1: the "radius 6" family was radii 6 AND 7 (6750 = 2 x 3375). Exact recovery is the invertibility of a noiseless square
   linear system on a finite clipped box (any single radius works; condition numbers 1.9e5 to 3e6). In infinite space a single radius
   is not invertible: the beta kernel's Fourier transform is 4 pi R^2 j_2(kR)/k^2, zero at kR = 5.76, 9.10, ... "One global balance
   gives no local gravity" is close to automatic (with one constraint, psi is a parabola). The link to many-fingered time is
   interpretation, not evidence.
2. Test 2(a): compare with Newton in the same Dirichlet box: psi/psi_Newton = 1.17, 1.12, 1.51, 0.75, 0.78 (14^3); M_eff/E = 1.08;
   least-squares balance residual 15%. NUMERICAL-PRECISION PROBLEM: in regions of radius >= 3, 1-11 modular modes have
   nu^2 - 1/4 at round-off; their epsilon is set by the clip and they carry 66-76% of the particle's delta<K>
   (delta<K>(R=4) = 29.3, 26.3, 22.3, 18.2 for clip 1e-14 ... 1e-8). The particle results, and the earlier first-law
   locality checks for R >= 3 (equilibrium.py, massive*.py, improved.py, rule_b.py), must be redone in extended precision.
3. Test 2(b): the vacuum decoupling is largely built in. delta<K> measures energy with the OLD Hamiltonian, and the old-H energy of a
   shifted vacuum is zero at first order (referee: -8.8e-4 against sum <phi^2>/2 = 297). The "0.3% of the naive pull" headline
   compared against a cutoff-dominated quantity; against the finite, m-dependent part of <phi^2> the ratio is ~4-6%, and in a box it
   is size-dependent. Withdrawn as a headline. With only 3 radii the area-law split is a 1-parameter fit to 3 numbers.
4. Non-conformal caveat: m^2 = 0.25 (mR ~ 1-2); Jacobson's delta X term for non-conformal fields was ignored.
5. Novelty: Alonso-Serrano & Liska (arXiv:2112.06301, 2008.04805) already argue that entanglement-equilibrium/thermodynamic
   derivations give unimodular gravity (vacuum energy does not gravitate); Cao & Carroll (1712.02803) derive linearised Einstein
   equations from entanglement equilibrium. At most, an explicit free-lattice numerical illustration might be new.
