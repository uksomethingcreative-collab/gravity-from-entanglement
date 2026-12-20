# Referee report: v11/horizons (horizon_split.py, RESULTS.md, scale_output.txt)

Check scripts in this folder: check_takagi.py (double precision, fails at large w/a from e^{pi w/a} cancellation, kept for the record),
check_takagi2.py (mpmath, the real check), check_D.py (dense-grid rerun of D(T), ramp scan), check_SI.py (SI table).

## 1. Decoherence functional - CORRECT
Two coherent states sourced by J_L, J_R: |<L|R>| = exp(-1/2 ||dJ||^2), ||dJ||^2 = g^2 m^2 ∫∫ s s [W_LL+W_RR-W_LR-W_RL]
= g^2 m^2 ∫dw/2pi |s~|^2 * 2(G0-Gd). So D = (g^2 m^2/2)∫... is the exponent of the overlap (D = <N>/2 in DSW language).
With G(w) = ∫ e^{+iwu} W(u) du the inertial support is w>0 (checked). Integrating over both signs of w is required: it is
what symmetrises the Wightman function (Hadamard part), and the w<0 Boltzmann tail is real physics in the accelerated case.
g^2 = 4 pi G reproduces -G m1 m2/r. No sign/ordering problem.

## 2. Takagi formulas - VERIFIED
Contour-shifted (Im u = -pi/a, where W = 1/(4pi^2[(4/a^2)cosh^2(ax/2)+d^2])) high-precision FT vs the stated G0, Gd:
max rel. error 2e-14 over a in {0.5,1,2}, d in {0,0.2,1,3}, w in [-3,8]. a->0 limit gives sin(wd)/(2 pi d).

## 3. Rate and SI table - CORRECT, one error
Sp(0) = (a/2pi^2)(1 - asinh u/(u sqrt(1+u^2))), u = ad/2 -> d^2 a^3/(12 pi^2); Gamma = G m^2 d^2 a^3/(6 pi). SI form correct.
'1-3%' claim: true for the listed (a,d) (0.2%-3.1%). Table reproduced; the BMV row implicitly uses m = 1e-14 kg, d = 250 um -
RESULTS should state these. MINOR ERROR: Planck row has a d/c^2 = 11, not 'about 100'; the exact formula there gives
~1e12 /s, 22x below the quoted 2e13. Quote the exact value or drop the row.

## 4. Numerics - ADEQUATE
Dense linear w grid (dw = 2pi/40L, cutoff 60, analytic-derivative s~) reproduces the repo table to <0.1% (T=80 inertial: 0.2%;
the repo's log grid slightly undersamples at large T). T=160 continues the trend. Inertial switching term scales ~1/r^2
(r = 0.5,2,8,32: 1.4e-1, 9.9e-3, 6.3e-4, 4.0e-5) - 'saturates, slower ramps reversible' confirmed. Accelerated slope = Gamma
to 4 digits; offset is constant in T but includes Gamma*(3r/4) from the ramps (grows at r = 32), consistent with 'slowness does not help'.

## 5. Comparisons / claims
- DSW (2301.00026): EM Rindler <N> ~ q^2 d^2 a^3 T, gravity ~ m^2 d^4 a^5 T, given only up to O(1) factors; their
  displacement is ALONG the acceleration (footnote: transverse similar). Scaling-only comparison is fair; the transverse
  choice (fixed proper separation, both branches same a, trivially Born-rigid) is cleaner. Say 'scaling agrees up to O(1)'.
  Quadrupole caveat is present and correct. MINOR.
- DSW's abstract calls the effect distinct from (larger than) decoherence by Unruh radiation, while RESULTS frames it as
  thermal noise at T_U. The thermal-noise reading is supported by later work (Wilson-Gerow, Dugan, Chen 2405.00804; DSW's local
  formulation) - cite that, or the framing looks like it contradicts DSW. MINOR-MODERATE.
- 'Same Rindler state as the modular (Bisognano-Wichmann) clock': true as a statement of shared input (KMS of the wedge-restricted
  vacuum), but it is textbook Unruh physics, not independent support for the framework. 'Reproduces DSW's mechanism in our
  framework' overclaims: nothing framework-specific is used - it is standard QFT with a scalar stand-in. MODERATE (wording).
- 'Horizon keeps absorbing which-branch info' is one picture; DSW note the inertial description (radiation to null infinity) is
  equivalent. 'Branches for good' should read 'irreversibly for observers outside the horizon'. MINOR.

Verdict: physics and numerics sound; fix the Planck row, state BMV parameters, soften the framework/BW claims.
