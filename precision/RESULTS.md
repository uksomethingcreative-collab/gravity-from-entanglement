# Extended-precision check of the particle's modular energy (referee point 4) — mp_check.py, local_pred.py

Exact delta<K_B> for a one-particle excitation at the centre of a ball of radius R, computed in mpmath (30-45 digits) from the
lattice's exact sine modes (no double-precision step), against double precision with the old clip and the local
(Bisognano-Wichmann) prediction 2 pi sum beta delta eps (improved energy density, xi = 1/6).

| Box | R | m^2 | exact | double (clip 1e-14) | local (improved) | exact/local |
|---|---|---|---|---|---|---|
| 8^3 | 2 | 0.25 | 17.454 | 17.454 | 14.076 | 1.24 |
| 10^3 | 3 | 0.25 | 25.152 | 25.153 | 22.028 | 1.14 |
| 11^3 | 4 | 0.25 | 33.278 | 29.976 | 28.236 | 1.18 (ball within 1 site of the walls) |
| 16^3 | 4 | 0 | 29.184 | 27.592 | 27.128 | 1.08 |
| 16^3 | 4 | 0.25 | 31.653 | 29.191 | 28.235 | 1.12 |

- R <= 3: double precision with clip 1e-14 is accurate (the key mode sits at nu - 1/2 ~ 2e-13). The referee's clip sensitivity came
  from larger clips cutting off real values. Earlier R = 3 results stand.
- R = 4: the dominant mode sits at nu - 1/2 ~ 1e-17 to 1e-16, below double-precision resolution; double precision under-reported
  delta<K> by 6-10%. Earlier R = 4 locality ratios were too low by that amount: e.g. improved.py's 1.017 (massless, centred) is
  really 1.08, and 1.015 (m = 1) is likely ~1.1.
- Corrected statement: for a lattice-scale particle, the exact response is local to within ~8% (massless) and ~12% (m^2 = 0.25) at
  R = 4, and 7-14% at R = 3, exceeding the local prediction. This excess matches the ~10-17% excess in the effective G found in
  test 2. The "within 2%" claims in NOTE.md section 5 (and option 3 step 3) were artefacts of the clip and are withdrawn.
- The particle is localised at the lattice scale (98% of its energy within one site), where the lattice's dispersion is far from
  relativistic; Bisognano-Wichmann locality is only expected for excitations smooth on the lattice scale. A smooth wave-packet test
  is the natural next check.
