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

- Slow separations (tau >> d/c) leave no radiated record, so the branches can recombine, provided nothing else has interacted with the field difference.
- Fast ones (tau of order d/c) leave radiation, and the branching is permanent.
- In BMV, tau / (d/c) is about 1e12 and the mass is tiny, so little is lost to radiation. But the beads still become entangled with each other through the field difference, which is the BMV effect itself.

## Reading
Branch geometries split for good when the difference is radiated away, or when any other system that feels the field difference records it (the other BMV bead, or a probe clock). Referee correction: the earlier 'only by radiation' was overstated. That needs Planck-scale masses moved at near light-speed timescales, or, presumably, extreme environments such as horizons. Gentle superpositions of gentle geometries can rejoin.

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
- **Referee: this script illustrates, it does not test.** The physical states are written by hand, the constraint check is a tautology, the visibility is abs(cos(w dPhi t/2)) by construction, and the tendency row is printed text.
- **Time is well defined.** Read off a physical clock, conditional evolution is defined in every branch, and no global time is needed. The relative phase between B's branches is m(dPhi_A + dPhi_B) per unit far-clock time (1000, exact): ticking rate times clock lag, as in option 1.
- **A clock beside a superposed mass becomes a which-branch detector.** Its ticking rate depends on B's branch, so B's interference visibility oscillates as abs(cos(w dPhi t/2)).
  - Under no-collapse mean-field gravity, A ticks at the averaged rate in both branches and the visibility stays 1. But Page-Geilker already rules that version out, and noise models such as Diosi-Penrose also reduce B's visibility. The distinctive signature is the oscillation and revival, or A-B correlations.
  - Referee: this is the same physics as BMV (a branch-dependent interaction energy) and is already published: Castro-Ruiz, Giacomini & Brukner, 'Entanglement of quantum clocks through gravity', arXiv:1507.01955 (PNAS 2017).
  - It is the BMV effect seen through a clock: 'each bead keeps its own clock', made operational.
- **B's own clock losing visibility is not a discriminator.** That is the Zych et al. effect in an external field (1105.4531). Both versions predict it, because the external potential differs between the two locations either way.
- **Penrose's 'which time?' objection.** In the constrained (timeless) picture, time is whatever physical clock you read. Different clocks give different, but each well-defined, relational evolutions. The ambiguity becomes a choice of reference clock, not an inconsistency. Referee: overstated. The toy's shared far-away clock and fixed background supply exactly the time identification Penrose says is missing, so it does not answer him. The relational line is in Castro-Ruiz et al. 1908.10165 and related work.

# Recoil follow-up (recoil.py)
**Set-up.** With recoil (mass and an equal 'lab' mass move +-d/2, so the centre of mass is fixed), the source difference has no dipole. This matches real gravity, where the leading radiation is quadrupole. d = 8, hold 400.

**D_dyn / D_static by ramp time tau:**

| tau | 16 | 32 | 64 | 128 | tail |
|---|---|---|---|---|---|
| no recoil (dipole) | 2.1e-1 | 5.3e-2 | 3.2e-3 | 1.6e-4 | tau^-3.5 (box artefact) |
| recoil (quadrupole) | 1.7e-2 | 1.4e-3 | 7.9e-5 | 4.2e-6 | tau^-4.0 |

- Recoil cuts the permanent part by 10-40x here, but that factor is box-specific; in the continuum the suppression grows like (tau/d)^2, about 8x to 1000x across this range.
- With recoil the tail is tau^-4, consistent with the quadrupole graviton number N ~ (m/m_P)^2 (d/c tau)^4 of Belenchia et al.
- Referee correction (major): the lattice tails are box artefacts, because at large tau every box mode sits in the ramp's fast-falling tail. In the continuum (referee/v11/check_ramps.py), the dipole tail is -2.0 for both sin^2 and sin^4 ramps, while the lattice gave -4.3/-4.0 (sin^2, L = 64/128) and -11.5/-3.6 (sin^4). The quadrupole continuum tail is -4.0 (sin^4) and about -3.8 (sin^2, an extra log from the ramp's kink). So the -4 above is the right answer only partly for the right reason.

# Literature check (agent, 20 Dec 2026)
**Known**
- Branches split for good only when the difference is radiated, and slow recombination is reversible: Unruh 1110.2199 ('false loss of coherence'); Belenchia et al. 1807.07015, 1905.04496.
- Belenchia et al. 1905.04496 add that adiabatic recombination does not restore coherence if a second body has interacted with the field.
- The coherence threshold Q < (cT)^2 gives m ~ m_P at T ~ d/c (Belenchia et al.).
- Horizons make the split permanent even for slow processes, with decoherence growing in time: Danielson, Satishchandran & Wald 2205.06279; for any Killing horizon, 2301.00026.
- The static overlap exp(-(m/m_P)^2 ln(d/a)/pi) is a standard coherent-state calculation, not new.

**Diosi-Penrose**
- tau = hbar / Delta E_DP. Donadi et al. 2111.13490 bound the smearing radius R0 > 0.54e-10 m, which rules out the parameter-free version.
- Variants survive (2610.35608).

**Penrose's time objection**
- It is recast relationally by Castro-Ruiz et al. 1908.10165, Giacomini & Brukner 2012.13754 and Foo, Mann & Zych 2302.03259. Our Page-Wootters result fits that line. It is not a consensus answer, and nobody derives E_G/hbar from it.
- Zych et al. 1105.4531: proper time as which-path information (B's own clock in branch_clocks.py).

**Possibly new (modest, after referee)**
- An explicit side-by-side of the branch law (splitting by radiation, by records in other systems, or by horizons) with Diosi-Penrose (spontaneous collapse).
- Withdrawn: the 'factor 2' (each sudden jump radiates one static dressing difference and the two add; on the lattice it swings from 1.87 to 2.22 with hold time). Withdrawn: the probe clock as new (Castro-Ruiz, Giacomini & Brukner 1507.01955).

Referee report: referee/v11/REPORT.md. The horizons/ calculation was added after the referee pass and has not been refereed.
