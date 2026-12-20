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
