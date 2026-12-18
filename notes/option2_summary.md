# Option 2: space from entanglement — does energy bend it like gravity?

Toy: free massless scalar on a lattice (fixed edges), ground state; emergent bond length d = -log(I/I_ref) from nearest-neighbour
mutual information (Cao–Carroll–Michalakis, arXiv:1606.08444). Add a local energy defect (on-site dw^2). Code: emergent.py, run3d.py, run2d_and_big3d.py.

| Gravity's signature | Result |
|---|---|
| Energy stretches nearby space | yes (bonds lengthen) |
| Proportional to mass | yes: ratio 1.96-1.98 when the defect doubles |
| Two masses add | yes: ratio 1.000 |
| Long range (1/r in 3D) | NO: falls as ~1/r^4 in 3D (outer local slopes -3.7, -4.2 at L=20), ~1/r^2 in 2D (outer slope -1.9, L=64) |

Explanation: entanglement is built from field correlations (1/r^(d-1)); a local perturbation changes it at second order in the
correlator, ~1/r^(2(d-1)). Newtonian gravity needs the Laplacian Green function, 1/r^(d-2). So matter entanglement read as
geometry gives a short-range, gravity-shaped but not gravity-sized response.

Missing ingredient in the literature: geometry must be its own degree of freedom whose entanglement balances matter's
(entanglement equilibrium: Jacobson, arXiv:1505.04753; in this lattice setting Cao & Carroll, arXiv:1712.02803).
Imposed region by region, that balance acts like Gauss's law and gives the long-range field.

## Option 2b: add the balance rule (entanglement equilibrium)
Rule: in every ball, space's own entanglement (area term, coefficient 1/4G) changes to cancel the change in matter's.
- Analytic: with a local modular Hamiltonian, the rule is Poisson's equation; for a point energy E, psi = G E / r exactly
  (delta A|_V = -4 pi a (R^2-d^2)/R matches 2 pi E (R^2-d^2)/(2R) with a = G E).
- Numerical test of the non-trivial input (equilibrium.py, L = 16, one-particle excitation at the centre, 98% of its energy within r<=1):
  exact delta S_B = delta<K_B> vs local prediction 2 pi sum beta delta eps: ratio 1.005-1.08 for R = 3-4, ~1.2 for R = 2 (lattice).
- Resulting geometry (equilibrium_bigbox_output.txt, 81^3 box): psi*r/E = 1.06, 1.04, 0.97, 0.94 at r = 1-4; local slopes -1.03 to -1.2
  in the interior (fixed edges at r = 40 steepen the tail). Compare raw entanglement response ~1/r^4.
- Strength: if space's own entanglement is the field's vacuum entanglement (induced gravity), area-law coefficient eta = 0.030 per
  unit area, G = 1/(4 eta) ~ 8 lattice units (Planck length ~3 lattice spacings) for one scalar field.
Status: a numerical demonstration of Jacobson's result in the Cao-Carroll setting, not a new result. Limits: static, first order,
spatial conformal factor only (the clock part, g_00, is not derived here), balance rule assumed rather than explained, one free field.
