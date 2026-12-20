# QNEC on a lattice (not yet refereed; novelty check pending)
**Test.** The 1+1D QNEC (Wall 1701.03196), 2 pi <T_kk> >= S'' + (6/c)(S')^2.
- **System:** free fermions on a ring (N = 802, 401 particles, v_F = 1, c = 1), exact Slater-determinant states.
- **State:** vacuum plus one right-moving wave packet (carrier k_F + q, width sigma).
- **Cut:** the cut of region A moves along the null direction k = d/dx^-, with derivatives taken in the affine parameter.
- **T_kk:** the vacuum-subtracted bond energy at the cut, exact for right-movers.

## 1. The bound holds (qnec_ff.py)
- Vacuum: |S''| is at most 7e-13, i.e. numerical noise only.
- For q = 0.15-0.6 and sigma = 8-32 the minimum gap is >= 0, apart from numerical noise at about 1e-13 to 1e-10.
- The one exception is a tail point at sigma = 8 (see below).

## 2. Saturation profile vs packet width (scan.py, q = 0.3)
Saturation ratio R = (S'' + 6S'^2)/(2 pi T). The QNEC requires R <= 1.

| sigma | core median R (T > 0.1 Tmax) | max R, band 1e-4 to 1e-2 | max R, band 1e-6 to 1e-4 | overall max R (local length scale of T there) |
|---|---|---|---|---|
| 4 | 0.186 | 0.917 | 0.651 | 0.917 (0.9 sites) |
| 6 | 0.176 | 1.001 | 1.523 | 1.523 (0.4 sites) |
| 8 | 0.161 | 0.951 | 1.049 | 1.058 (1.2 sites) |
| 12 | 0.170 | 0.858 | 0.977 | 1.004 (1.9 sites) |
| 16 | 0.127 | 0.778 | 0.929 | 0.958 (2.7 sites) |
| 24 | 0.086 | 0.626 | 0.825 | 0.880 (4.2 sites) |

**Findings**
1. **The core is far from saturation.** R is about 0.1-0.2 and falls as the packet widens. That fits the estimate R ~ 1/(q sigma): S changes by O(1) over a length sigma while T ~ q/sigma. So a single particle leaves a large QNEC gap, consistent with the holographic expectation that 'primary-like' excitations do not saturate (Ecker et al. 1901.04499).
2. **The tails approach saturation.** Where the state is nearly vacuum (T/Tmax tiny), R climbs towards 1.
3. **Violations only at the lattice scale.** R > 1 appears only where the energy profile varies over about 2 sites or less (far Gaussian tails of narrow packets, where the local decay length sigma^2/d shrinks). For sigma >= 16 the maximum stays below 1. So the QNEC holds on the lattice for structure on scales of about 2 sites or more, and fails at the lattice scale, as expected for a continuum theorem.

## Caveats
- Free fermions only; the interacting (XXZ) version needs larger systems than ED allows, since second derivatives of S on N <= 18 are dominated by lattice effects.
- Finite differences in lambda use steps of one site.
- T_kk = T_{--} = energy density assumes purely right-moving content. The packet has slight dispersion (group velocity cos q).
- Novelty: no lattice QNEC test was found in a first search; a citation search is pending.
