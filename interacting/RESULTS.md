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
