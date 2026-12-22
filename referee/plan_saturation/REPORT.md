# Pre-referee: "QNEC saturated in interacting theories" lead (2026-12-22)
**Read:** 1802.02584 (full text: intro, App. B.2); 1906.08274 (abstract and intro); 1909.00919 (abstract and fn. 20). Abstracts only: 1901.04499, 1710.09837, 2510.13961, 2109.09914. INSPIRE list of all 66 papers citing 1802.02584, titles only.

## 1. What is conjectured
- **The claim.** S''_vv = 2pi<T_vv>, but only for the coefficient of delta^(d-2)(y-y') in the transverse second variation (the "diagonal" QNEC).
- **Scope.** d > 2, with an interacting UV fixed point. The authors' own footnote says their techniques are "not directly applicable to two dimensions".
- **Mechanism** (App. B.2; 1906.08274). In free theories a term Q ~ <d phi>^2 has exactly the dimension of a delta function. An anomalous dimension smears it into an off-diagonal piece.
- **Diagonal is not total.** Diagonal saturation does not imply that the integrated QNEC saturates (Mezei-Virrueta fn. 20).
- **No 2D version.** In d = 2 the surface is a point, so there is no diagonal/off-diagonal split. The conjecture has no 2D content.
- **2D evidence points the other way.** In holographic CFT_2, Wall's QNEC saturates only for conformal transformations of the vacuum. Primaries are gapped (gap h/4 at large h; 1901.04499).
- **So 2D saturation depends on the state, not on the interactions.** I found no 2D follow-up claiming otherwise (from titles only, so the search is not exhaustive).

## 2. Is there a sharp 1+1D statement?
**Single-particle packet: drop it.**
- XXZ flows to a free compact boson, so it is "free" in the LLS sense.
- For K != 1 the fermion fractionalises into right and left lumps of charge (1 +- K)/2. That breaks T_kk = T_--.
- The core gap R ~ 1/(q sigma), which is O(1) entropy over energy q, holds in any CFT. Nothing predicts it closing.

**2+1D: infeasible.** Isolating the delta term needs cutoff << l << state scale and (Ml)^(2 gamma) << 1. Cylinders of width 6-10 cannot do that.

**A sharp statement that does exist (the 2D analogue of LLS's own Q term).**
- A U(1) current has protected dimension 1 in 2D, so <J>^2 enters T_kk for any K.
- A current-coherent state exp(i int fJ) factorises across the cut up to a phase. So ΔS = 0, T > 0 and R = 0 in the continuum, for all K.
- On the lattice, the phase imprint exp(i eps sum f_j n_j) is a product of on-site unitaries, so ΔS = 0 exactly at t = 0. Any later ΔS comes only from irrelevant terms.
- Contrast with the existing energy kick: R -> 1 (Virasoro state) against R -> 0 (U(1) state), at every Delta.
- **Confirmatory only:** this is a textbook continuum fact.

## 3. Optional pre-registered test
- **State.** Phase-imprint kick, Gaussian width w, eps such that the maximum phase gradient is 0.1.
- **Estimator.** Unchanged: windowed core median at th = 0.3 (0.2 and 0.5 as systematics), two-site differences, three T definitions, factor v, chi >= 192.
- **Free reference.** Exact, with hopping v and the same geometry.
- **Runs.** Delta in {0, +0.5} x w in {8, 12}, plus a TEBD-vs-exact null check at Delta = 0, w = 8 (|dR| <= 5e-4). That is 5 points, about 8-15 h.
- **Expected outcome.** |R| <= 0.05 at w = 12, for every Delta and every definition, and decreasing with w.
- **If R(Delta != 0) instead rises towards 1:** suspect the estimator or the code before any physics.
- **No exponent claims** unless they meet the step-2 rule.

## Verdict
**DROP** the LLS lead as a 1+1D test.
**MODIFY (optional, low priority):** run the current-kick contrast only if a cheap confirmatory point is wanted.
