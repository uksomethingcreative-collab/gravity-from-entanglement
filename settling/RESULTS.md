# Settling model, step 1: can gravity come from the whole settling to its lowest energy? (stiffness.py)

Model: scalar field on a periodic 10^3 lattice in a static conformally flat metric e^{2 psi}; space's shape psi is free; the only cost
of bending space is the field's own zero-point energy (Sakharov induced gravity). Ripples psi = eps cos(kx) at fixed total volume.

| k (1/lattice spacing) | 0.628 | 1.257 | 1.885 | 2.513 |
|---|---|---|---|---|
| second variation of E0 per site | +2.417 | +2.501 | +2.599 | +2.674 |

Fit: a + b k^2 with a = 2.42 (flat, vacuum-energy-like cost) and b = 0.043 (bending stiffness). Flat space is stable, but the
induced "gravity" is screened: range sqrt(b/a) = 0.13 lattice spacings. The cosmological-constant-like term beats the gravity-like
term by a factor of ~57 at the lattice scale, and by more at every larger scale.

Reading: settling to minimum energy gives no long-range gravity unless the vacuum-energy term is cancelled, which is the
cosmological constant problem appearing inside the toy. Contrast: the entanglement balance (option 3, vacuum_shift.py) was
essentially blind to vacuum energy (R^4 term ~1e-3 of the area term). So the balance is not energy minimisation. In GR the
balance at this order is the Hamiltonian constraint (G_00 = 8 pi G T_00), which exists because there is no external time
(time-reparametrisation invariance); the cosmological constant enters Jacobson's derivation only as an integration constant.
