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

# Referee check (referee/qnec/REPORT.md); supersedes parts of the findings above
**Normalisation confirmed** (matches Kibe-Roy 2503.17448, Eq. 1.2):
- T_kk = T_{--} = the full vacuum-subtracted energy density for a right-mover.
- lambda advances by 2 per step.
- An independent chiral thermal state (which saturates in the continuum) gives R = 1.013 / 1.003 / 1.0007 at beta = 10 / 20 / 40, stable in L and in step size.
- An independent re-implementation reproduces the table to 3 decimals. N = 1602 matches N = 802. The clip is harmless.

**New finding (from the referee's check).** For the near-saturating chiral thermal state, R - 1 is about +1.3/beta^2. The lattice overshoots the QNEC by O((a/l)^2) at every scale, not only at a 2-site scale. Finding 3 above ('holds on scales >= ~2 sites') is therefore withdrawn as stated. The correct statement is that lattice corrections violate the bound at relative order (a/l)^2 for states near saturation, while states far from saturation (single-particle cores) satisfy it with a large margin.

**Step dependence (major).** With even-only steps (d lambda = 4), max R is 4.07 / 1.51 / 1.22 / 1.07 / 0.92 for sigma = 6 / 8 / 12 / 16 / 24. So the 'sigma >= 16 stays below 1' threshold and the 2-site scale come from the finite-difference method. 'Tails approach saturation' is not shown to survive the continuum limit: in the 1e-6 to 1e-4 band, R falls with sigma (0.98 / 0.93 / 0.83).

**Interpretation (moderate)**
- At the energy peak R is negative (S'' < 0), so the 'core median' mixes signs.
- From a q scan, q sigma R is about 0.6 once q sigma >= 5, while R sits near 0.2 for q sigma of 1-3. So the 1/(q sigma) scaling is only asymptotic.
- The link to Ecker et al. 1901.04499 (holographic, large c) is a loose analogy only.
- The group velocity is cos q, so the packet is not purely right-moving (about a 2% effect).
- The two-endpoint region is not strictly the single-cut QNEC; a single-cut version agrees within 1-2%. At sigma = 24 the far endpoint causes a spurious -3.4e-7 gap.

**Novelty.** No lattice QNEC numerics were found, but the citation search failed (Semantic Scholar blocked, INSPIRE query unsuccessful). Still unconfirmed.

**Possible next step.** Derive the O((a/beta)^2) lattice correction for the chiral thermal state analytically (from the cos-k dispersion), to check its coefficient (about 1.3) and sign. It is a small, sharp and possibly new result.
