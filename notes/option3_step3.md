# Option 3, step 3: does the balance survive heavy matter? (space's own entanglement as the partner, "induced gravity")

Test (massive.py, massive_offset.py, improved.py; L = 16, one-particle excitation, balls R = 2-4, field mass m, Compton length 1/m):
first-law locality = exact delta<K_B> / local prediction 2 pi sum beta delta eps.

With the conformally improved energy density (xi = 1/6), R = 4, particle offset d from the ball centre:
| m (Compton length) | d=0 | d=1 | d=2 | d=3 (1 site from edge) |
| 0 (inf) | 1.017 | 1.004 | 0.998 | 1.151 |
| 0.5 (2) | 1.033 | 1.039 | 1.025 | 1.166 |
| 1.0 (1) | 1.015 | 1.043 | 1.053 | 1.170 |
- Massless case validates the method (within 2% away from the edge). Heavy fields add only ~2-5% non-locality up to mR = 4.
  The d = 3 excess (~15%) is the same for all masses: lattice edge effect.
- Space's own entanglement weakens with mass: eta = 0.0287 (m=0), 0.0272 (0.25), 0.0240 (0.5), 0.0171 (1.0) -> induced G = 8.7 to 14.6
  lattice units. Heavy fields contribute less, so G is set mainly by the light fields (species problem unchanged).
Verdict: option 1 survives this test for particle-like excitations. Not probed: mR >> 4 (lattice too small), and the specific
literature obstacle (Casini-Galante-Myers 1601.00528; Speranza 1602.01380), which concerns changes of the vacuum through relevant
operators (R^{2 Delta} terms), not particle excitations. That is the next test: vary the mass slightly and compare delta S_ball
with 2 pi Int beta delta<T00>.

## Step 4: the literature's obstacle — change the vacuum itself (vacuum_shift.py, L = 20, balls R_eff = 1.7-4.5)
dS_ball/dm^2 (exact entanglement change per unit shift of m^2 everywhere):
- m^2 = 0.25: area term alone fits to 2.4% rms (a = -0.177 per R^2, i.e. d(eta)/dm^2 = -0.014 per unit area);
  adding R^4 (cosmological-constant-like) or R^2 log R improves to 0.9-1.2%; b(R^4) = -7e-4 (negligible).
- m^2 = 1.00: area term alone 3.0% rms (a = -0.081); with an extra term 1.2-1.7%.
- Consistency: d(eta)/dm^2 from this fit (-0.013 at m^2 = 0.25) agrees with the eta(m) values measured directly
  (0.0272 -> 0.0240 -> 0.0171 for m^2 = 0.0625, 0.25, 1).
Reading: changing the vacuum mostly changes space's own entanglement density, i.e. shifts the induced G. That is absorbable
(G depends on the field content and masses, as in Sakharov/Jacobson induced gravity), not a break of the balance.
The continuum's known R^2 log R piece (Delta = d/2) cannot be excluded: at most ~10% of the area term over this range of R.
Real-world size of the G shift: d ln G / d ln m^2 ~ (m / cutoff)^2, ~1e-45 for the electron with a Planck cutoff: unobservable.
Overall: option 1 passes both obstacle tests at the toy's precision. The balance is consistent; it is still not explained.
