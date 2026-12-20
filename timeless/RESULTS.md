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
