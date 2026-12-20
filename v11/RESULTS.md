# v1.1 work in progress: when do branches of geometry split for good? (branch_split_when.py)

Under the branch law each branch carries its own field state (gravitational dressing). Toy: a quantised massless scalar on a 64^3
periodic lattice, g^2 = 4 pi G, so the static attraction is Newton's. Mass m at x0 (branch L) or x0 + d (branch R); the mass's size is a.

## 1. How different the two geometries are while apart
|<L|R>| = exp(-D_static), with D_static = pi (m/m_P)^2 S(d).

| d/a | 1 | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| S | 0.152 | 0.230 | 0.305 | 0.374 | 0.437 |

The slope is 0.096 ln d; the continuum gives 1/pi^2 = 0.101. So

    D_static ~ (m/m_P)^2 ln(d/a) / pi.

The two branches' geometries become distinguishable only around the Planck mass (m_P = 21.8 micrograms). For a BMV bead, (m/m_P)^2 = 2e-13.

## 2. When the split becomes permanent
Split, hold, recombine (d = 8a, hold 200a/c, smooth ramps of duration tau). What is left over is radiation, and that is irreversible.

| tau (a/c) | 0.1 | 1 | 4 | 16 | 64 |
|---|---|---|---|---|---|
| D_dyn / D_static | 1.96 | 1.74 | 0.85 | 0.19 | 0.001 |

- Slow separations (tau >> d/c) leave no record, so the branches can recombine.
- Fast ones (tau of order d/c) leave radiation, and the branching is permanent.
- In BMV, tau / (d/c) is about 1e12 and the mass is tiny, so the law predicts the coherence survives.

## Reading
Branch geometries split for good only when the difference is radiated away. That needs Planck-scale masses moved at near light-speed timescales, or, presumably, extreme environments such as horizons. Gentle superpositions of gentle geometries can rejoin.

## Contrast with the noise version
Diosi-Penrose collapse (a 'tendency plus noise' model) gives a rate E_G/hbar that grows with the gravitational self-energy, with no reversibility. The two make different predictions, which experiments could separate.

## Caveats
- A scalar radiates from its dipole, while gravity radiates only from its quadrupole, so the true radiative part is smaller still.
- The Newtonian part of real gravity is a constraint fixed by where the matter is, not a free field, so (1) is an upper-bound picture.
- Closely related known work: Belenchia et al. 1807.07015 (radiation and Planck-scale thresholds in the BMV gedankenexperiment); Danielson, Satishchandran & Wald on decoherence by horizons. Not yet checked in detail.

# Branch clocks in a timeless whole (branch_clocks.py)
**Set-up.** Page-Wootters: no external time. The total state satisfies the constraint branch by branch (exact null space with a finite far-away clock R), and time is read off clock R. Source mass B is superposed (branch L or R). A probe clock A sits beside B, and B carries its own internal clock. Weak field: rest energy (1+Phi)(m + H_int).

**Visibility of B's superposition against far-clock time:**

| t | 0 | .02 | .05 | .1 | .15 | .2 |
|---|---|---|---|---|---|---|
| no clocks ticking | 1 | 1 | 1 | 1 | 1 | 1 |
| probe clock A ticking (sits in B's field) | 1 | .980 | .878 | .540 | .071 | .416 |
| prediction abs(cos(w dPhi_A t/2)) | 1 | .980 | .878 | .540 | .071 | .416 |
| B's own clock ticking (external field) | 1 | .995 | .969 | .878 | .732 | .540 |
| prediction | 1 | .995 | .969 | .878 | .732 | .540 |

**Findings.**
- **Time is well defined.** Read off a physical clock, conditional evolution is defined in every branch, and no global time is needed. The relative phase between B's branches is m(dPhi_A + dPhi_B) per unit far-clock time (1000, exact): ticking rate times clock lag, as in option 1.
- **A clock beside a superposed mass becomes a which-branch detector.** Its ticking rate depends on B's branch, so B's interference visibility oscillates as abs(cos(w dPhi t/2)).
  - This is the discriminating signal: under the tendency (one averaged geometry), A ticks at the same averaged rate in both branches and the visibility stays 1.
  - It is the BMV effect seen through a clock: 'each bead keeps its own clock', made operational.
- **B's own clock losing visibility is not a discriminator.** That is the Zych et al. effect in an external field (1105.4531). Both versions predict it, because the external potential differs between the two locations either way.
- **Penrose's 'which time?' objection.** In the constrained (timeless) picture, time is whatever physical clock you read. Different clocks give different, but each well-defined, relational evolutions. The ambiguity becomes a choice of reference clock, not an inconsistency. This matches quantum-reference-frame treatments (literature check pending).
