# Corner 3: does the local balance survive interactions? (XXZ chain; not yet refereed)
**Model.** XXZ chain = interacting fermions via Jordan-Wigner, solved by exact diagonalisation (N = 16-18, open ends).
- Region: the first l sites, at an open end.
- Probe: one smooth wave-packet particle added (as in chain1d case 1).
- Measured: exact d<K_A> = Tr(d rho_A K_A).
- Compared against: the local (Bisognano-Wichmann / boundary-interval) prediction (2 pi/v) sum beta de, with the interacting sound speed v = pi sqrt(1-Delta^2)/(2 arccos Delta).

## Controls
- **ED code.** At Delta = 0, ED agrees with the free-fermion correlation-matrix method to 4 digits (N = 14 and 18).
- **Free fermions, large N = 400.** ratio 1.016 (l = 10) and 1.002 (l = 20). At l >= 40 it collapses (0.87, 0.47, 0.22); that is the double-precision limit seen before, not physics.
- **First attempt discarded** (xxz.py, ff_check.py). A bond-strength bump only deforms the ground state, leaving 2k_F ripples and a near-zero net energy change. The free control gave about 1.1 even at l = 160, so it is a bad probe of the local form.

## Precision scan (precision_scan.py, N = 16)
K_A's eigenvalues are capped at a floor; a result is trusted only where it is stable as the floor is lowered. 'None' = no cap.

| Delta (v) | l | floor 1e-12 | 1e-14 | none |
|---|---|---|---|---|
| 0 (1.000) | 5-8 | 1.019-1.024 | 1.020-1.024 | same (stable) |
| +0.3 (1.184) | 5-8 | 1.015-1.031 | 1.020-1.031 | drifts up to 1.11 |
| +0.6 (1.355) | 5-8 | 1.004-1.038 | 1.015-1.038 | drifts up to 1.28 |
| -0.3 (0.799) | 5-8 | 0.999-1.012 | 1.006-1.013 | drifts up to 1.17 |
| -0.6 (0.568) | 5-8 | 0.90-0.96 | 0.93-0.97 | drifts up to 1.88 |

- For Delta from -0.3 to +0.6, the trusted ratio is 1.00-1.04, the same 2-4% level as the free control at these tiny sizes.
- At Delta = -0.6 (strong attraction) it sits 3-7% below 1 and is still moving with the floor, so it is not converged.
- The interacting ground state's smallest Schmidt values are below double precision. That is why the 'none' column runs away (ED l = 10 earlier: 1.6-2.6).

## Reading
Interactions do not visibly break the local balance at these sizes: for moderate interactions, gravity sourced by modular energy is as local as in the free case. Strong attraction is inconclusive, and needs extended-precision ED or DMRG with larger regions.

## Known
The lattice Bisognano-Wichmann form for interacting critical chains has been studied before (e.g. Giudici, Mendes-Santos, Calabrese & Dalmonte 2018, XXZ via BW; Mendes-Santos et al. 2019, corrections). Not yet checked in detail. Our first-law test with a particle probe is consistent with that work, so expect this to be known-type.

# Referee check (referee/interacting/REPORT.md); corrections supersede the tables above
**Confirmed**
- Setup: XXZ convention, v (Giudici et al., Eq. 28), Jordan-Wigner construction.
- The boundary-interval beta (Cardy-Tonni 1608.01283, Eq. 42).
- The ED code, against the free method.

**Wording.** This is a test of the operator (BW) form of K on a particle state, not of the first law; the state change is O(1).

**Precision (high).** The floor scan gives lower bounds, not converged values: on near-pure modes d_i >= 0, so flooring only lowers the result. The real limit is Schmidt values below about 1e-16, which cannot be stored next to values of order 1; up to 12% of the change sits on such modes, some down to 1e-50. The referee refined the ground states to 60-90 digits:

| Delta | N | l | ratio (high precision) |
|---|---|---|---|
| -0.6 | 16 | 5 / 6 / 7 / 8 | 0.970 / 0.975 / 0.982 / 0.995 |
| -0.6 | 18 | 5-9 | 0.970 -> 0.994 |
| -0.3 | 16 | 5-8 | about 1.01 |
| +0.3 | 16 | 5-8 | 1.02-1.03 |
| +0.6 | 16 | 5-8 | 1.03-1.04 |
| free, N = 400 | | 10 / 20 / 40 / 80 / 160 | 1.016 / 1.009 / 1.0065 / 1.0057 / 1.0052 |

- The free collapse at l >= 40 was the 1e-15 clip, not physics. The earlier 1.002 at l = 20 was contaminated; the true value is 1.009.
- Strong attraction is NOT 3-7% low: it rises toward 1 with l. At fixed l the ratio falls slowly with N, so the large-l limit is still open.

**Offsets (medium).** Moving the cut by half a site changes the ratio by 10-20% at l = 6-8 and by 5% at l = 20. Agreement at the 2-4% level at these sizes is therefore weak evidence; only trends with l are informative.

**Revised reading.** Across -0.6 <= Delta <= 0.6, the operator BW form holds to within a few per cent, the same as the free control, and the attractive case approaches 1 as l grows. 'Interactions do not break the local balance' is an interpretation, within the cut-offset ambiguity, not a measured difference.

**Literature**
- Giudici, Mendes-Santos, Calabrese & Dalmonte 1807.01322: XXZ, about 2% errors that shrink with L.
- Mendes-Santos, Giudici, Dalmonte & Rajabpour 1906.00471 (PRB 100, 155122): Delta = 0, 0.5, 0.9.
- Zhang et al. 2003.00315: XX and Ising chains.
- The conclusion is known. The particle-probe test on the attractive side was not found in the literature, but it adds little.

**Next, if pursued.** Larger l at fixed l/N (DMRG, or refined ED at N = 20-22), fitting an effective cut offset or velocity for each Delta.
