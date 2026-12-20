# Referee report: qnec/ (lattice QNEC, free-fermion ring)
Files in this folder: check_thermal.py (+_L), check_pipeline.py, check_details.py and their *_output*.txt / out_*.txt.
Some N=1602 runs were cut short when the session restarted; the rows that finished are in the out_* files.

## 1. Statement and normalisation: CORRECT
- The 1+1D form 2pi<T_kk> >= S'' + (6/c)S'^2 matches Kibe-Roy 2503.17448 eq. 1.2 (HTML read). Wall 1701.03196 itself was not opened.
- x^- = t - x, and a right-mover f(x-t) sources T_--. T_tt = T_++ + T_--, so for purely right-moving content T_-- equals the full
  vacuum-subtracted energy density. No factor 1/2, 2 or 4 is needed.
- Each step (t+1, x-1) advances lambda = x^- by 2, so the /4 in S' and S'' is right. Check: 2pi*sum(T) = 0.951 vs 2pi E/(1+cos q) = 0.948.
  (The "integrated" columns omit d lambda = 2 on both sides. This is cosmetic.)
- **Independent check (check_thermal.py).** In a chiral thermal state on the same lattice the continuum QNEC must saturate, and it does:
  R = 1.0134, 1.0030, 1.0007 for beta = 10, 20, 40, stable in L and in the finite-difference step.
  This confirms c = 1, the 6/c factor, T_-- = lattice energy density, and lambda = x^- in sites.
- **New finding.** R - 1 ~ +1.3/beta^2 > 0. Near-saturating states exceed the bound by O((a/l)^2) at every scale, not only at the 2-site scale.

## 2. Conventions: OK
- C = U U^dag equals <c^dag c>^T. This leaves the spectrum unchanged and gives the same Re part for the bond.
- The bond-energy sign and value check out (see the energy sum above).
- The packet projection gives an exact Slater determinant, and 401 particles on 802 sites is a closed shell.
- My independent re-implementation reproduces the author's table to 3 decimals.
- Moving both endpoints along x^- is not the single-cut QNEC. A proper single-cut version ('one' mode: right endpoint moved along x^+,
  left-mover vacuum and Casimir handled) agrees to within 1-2%.
- Minor: the two-endpoint construction gives a spurious gap of -3.4e-7 at sigma = 24, at the end of the run where T = 0
  (right-endpoint contamination). The 'one' mode has no such gap. It is unreported because of the T > 1e-7 Tmax filter.

## 3. Precision and robustness
- Clipping at 1e-15 is harmless: masking the eigenvalues instead gives identical results. Vacuum noise is 7e-13, far below the tail signals.
- No even/odd staggering was seen.
- **MAJOR (for the claims, not the code).** The tail results depend on the finite-difference stencil. With even-only steps (d lambda = 4):
  - max R = 4.07 / 1.51 / 1.22 / 1.07 / 0.92 for sigma = 6 / 8 / 12 / 16 / 24;
  - against 1.52 / 1.06 / 1.00 / 0.96 / 0.88 with single steps.
  So "sigma >= 16 stays below 1" and the "about 2 site" threshold are properties of the method.
- In the 1e-6 to 1e-4 band, R falls as sigma grows (0.98, 0.93, 0.83 for sigma = 12, 16, 24). "Tails approach saturation" is therefore
  not shown to survive the continuum limit.
- N = 1602 matches N = 802.

## 4. Interpretation
- **Core.** At the T peak, R is actually negative (S'' < 0). The "core median" mixes signs.
- **Scaling.** The q-scan (check_details) gives q*sigma*R_median ~ 0.6 for q*sigma >= 5, but R is flat at ~0.2 for q*sigma ~ 1-3.
  The 1/(q sigma) scaling holds only asymptotically, and the RESULTS table (q = 0.3, sigma = 4-12) does not itself show it.
- **Link to 1901.04499 (abstract read).** That paper is about holographic large-c CFTs: vacuum-Einstein states saturate, and bulk matter
  breaks saturation. A c = 1 free-fermion wave packet is only a loose analogy, so "consistent with" should be softened.
- **Dispersion.** v_g = cos q, so the packet is not purely chiral. Using (e+j)/2 as T_-- would change R by ~2%.

## 5. Novelty (partial)
- Abstracts read: 2212.02609 (lattice Dirac negative energy, not QNEC), 2405.10228, 2503.17448 (analytic, spin chains only as future work),
  1901.04499.
- Titles seen only: 1910.07594, 2009.07040, 1710.09837, 2007.15025.
- I found no lattice or spin-chain QNEC numerics, but the citation search failed: Semantic Scholar was blocked and the INSPIRE refersto
  query did not parse. Novelty is therefore unconfirmed.
