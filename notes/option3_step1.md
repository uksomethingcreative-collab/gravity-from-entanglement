# Option 3, step 1: which reading of "the whole settles back towards balance" produces gravity?

| Rule | Precise form | Result |
|---|---|---|
| A: settling = maximising | each region maximises total (space + matter) entanglement at fixed volume | FAILS. dA/dV-fixed = (8 pi/15) R^4 lap(psi) (rules.py): space raises its own entanglement without limit by curving negatively, no matter needed. Flat space is not a maximum; runaway. |
| B: balance = conservation of entanglement | delta S_space = -delta S_matter exactly | FAILS. A classical lump (coherent state, energy 2.198) changes no region's entanglement (exact), so would not gravitate (rule_b.py). Contradicted by every gravitating classical body (and lunar-ranging tests of active gravitational mass). |
| C: balance of modular energy | delta(area)/4G = -2 pi delta<K>, K = the region's modular Hamiltonian | WORKS (option 2b): gives Newton's 1/r. Particle and classical lump give the same delta<K> (22.12 vs 22.13 at R=3) and the same gravity. Equals entanglement balance only for small first-order changes (first law). This is Jacobson's equilibrium / GR's energy sourcing. |

Interpretation: what space balances is energy seen through each region's entanglement, weighted by beta(x) = (R^2 - r^2)/(2R).
beta is the region's own modular "clock" (for a ball in a conformal theory the modular flow is a geometric time flow:
Hislop-Longo, Casini-Huerta-Myers). So the working balance is: energy, timed by each region's own clock.

Next (gap 2, the clocks): does the same rule give gravitational time dilation with the right strength relative to the bending of space?
GR requires both to equal GM/r (PPN gamma = 1; Cassini: gamma - 1 = (2.1 +/- 2.3) x 10^-5).

# Option 3, step 2 (gap 2): the clocks
Correction to the framing of option 2b: the toy's 1/r was the conformal factor Psi (bending of space). Slow bodies fall because of
Phi (g_00, clock rates); light feels Phi + Psi. So the toy had not yet produced falling.
Linearised Einstein tensor (clocks.py, sympy): G_00 = 2 lap(Psi); G_xx = (d_y^2 + d_z^2)(Phi - Psi); G_xy = -d_x d_y (Phi - Psi).
- Balance for regions at rest only fixes Psi; Phi is free -> no prediction for falling, gamma = Psi/Phi undetermined.
- Balance for regions in every state of motion (all frames, Jacobson 2015) adds G_ij = 8 pi G T_ij = 0 for static dust -> Phi = Psi,
  gamma = 1 exactly (Cassini: gamma - 1 = (2.1 +/- 2.3) x 10^-5).
- So the clock part comes from the balance holding for every moving observer, i.e. no preferred "time of the whole".
  A rule that held only in one frame would leave gamma free and add preferred-frame effects, which solar-system and pulsar tests
  bound tightly (PPN alpha_2 at the ~1e-9 level).
- Toy check (lorentz_check.txt): the lattice's own Lorentz symmetry at the region sizes used (R = 3-4) is good to ~3-5%;
  at 16 spacings, 0.16%.
- Consistent with option 1: Josh chose "each bead keeps its own clock" (no shared time), which is exactly the all-frames version.
