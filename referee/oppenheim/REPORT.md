# Referee report: oppenheim/vz_vs_cq.py, RESULTS.md, FORMULAS.md (20 Dec 2026)

Checks: `checks.py` -> `checks_output.txt`. Sources marked [read] were fetched (abstract or PDF via a summarising fetch tool, so equation details are second-hand); [memory] = not re-read.

## Verdict
The numbers for the minimal case are roughly right, up to a factor of 2. The third row of the three-worlds table ("CQ + VZ-sized noise -> BMV keeps coherence, no entanglement") does not hold up. It should be withdrawn or recast.

## 1. Tilloy-Diosi / DP (minor)
- TD 1509.08705 [read, PDF]. Eq. 37 gives E[drho drho] = -(1/(4 pi kappa G)) lap delta, and TD choose kappa = 2. That implies E[dPhi dPhi] = hbar G/(2|x-y|) delta(t-s). The script's hbar G/|x-y| is the kappa = 1 value, so it is 2x too large. Smearing (sigma/R0) is required, and the bead radius is the effective cutoff.
- In TD, the total decoherence (monitoring plus feedback noise, Eq. 41-42) equals the standard Diosi equation, (G/2hbar) int int [f,[f,rho]]/r. For the bead that gives (6/5 GM^2/R - GM^2/d)/hbar = **86/s**. The script's 172/s uses Penrose's E_G = 2(...) with tau = hbar/E_G. This is the known factor-2 convention ambiguity. Coherence is ~6-12 ms against the ~2.5 s BMV needs, so the conclusion stands. State the convention.
- The line "Atomic smearing is larger still" is true but negligible: the correction is 3e-8 for this mass at R0 = 0.54 A.
- The strain-like PSD 2 hbar G/(c^4 L) is the one-sided PSD of Phi/c^2. As an order of magnitude it is fine. Note that the TD/VZ ratio is identically ~ l_p/L, so the "30-39 orders" headline is a tautology.

## 2. Trade-off direction (major)
- The direction is read correctly: 4 D2 >= D0^-1 bounds decoherence from below given diffusion (2307.02557 [read]).
- What the script misses is that, per 2307.02557 Sec. 7.1 [read], the Newtonian limit has a **decoherence term proportional to sigma^2, with D2 = int sigma sigma**. Noise in the potential therefore decoheres the matter itself. That is why TD/DP, which balances the two terms (kappa = 2), is the *minimum*. Adding noise above that minimum raises total decoherence for the modes that resolve the superposition.
- The script's own mapping makes this concrete. VZ-sized Phi noise on the bead dephases it at ~1e31/s. The same formula with the TD noise reproduces the DP order (72/s), which is a consistency check.
- Long-wavelength noise does not dephase the bead, but it also does not relax the trade-off in the modes BMV probes, because the trade-off holds kernel by kernel.

## 3. VZ PSD (moderate)
- Li-Lee-Chen-Zurek 2209.07543 [read, PDF] give a peak of sqrt(S_h) ~ sqrt(alpha) 2.6e-23 /rtHz. The script's alpha l_p/c is ~400x larger: within a few orders, but not verified.
- At BMV modes (1 Hz, 250 um), the differential PSD is suppressed by (wL/c)^2 ~ 3e-23 without an IR cutoff, or (wL/c)^4 ~ 1e-45 with one (Eqs. 47, 61). With the cutoff, VZ falls *below* the TD minimum at BMV modes. Matching "at the same scale" is therefore not meaningful.
- VZ is metric/time-delay noise, not sourced Newtonian-potential noise.

## 4. Three worlds and novelty (major)
- Taken as white potential noise, VZ-sized noise gives acceleration noise of 5e-2 m/s^2/rtHz at 1 mm, against ~1e-15 from LISA Pathfinder [memory]. It also exceeds the allowed CQ diffusion window (Janse et al., 1e-35..1e-24, 11 orders) by ~20+ orders.
- "Long coherence needs strong diffusion" is the central claim of Oppenheim et al. 2203.01982 [read, abstract]. They propose mass-measurement and diffusion tests rather than BMV, so "coherence without entanglement" is already their generic CQ prediction. Only the VZ identification is new, and it fails on the points above.
- Kafri-Taylor-Milburn (minimal decoherence, no entanglement) is effectively row 2 [memory].
- Grossardt 2007.05762 [read, partial] covers acceleration-noise limits on BMV.
- DP with R0 >= 0.54 A is not excluded (Gran Sasso, Donadi et al. [memory]). The 86-172/s rate for a 1e-14 kg bead is untested.

## 5. Overclaiming
- "Third row is the new combination" and "visible jitter (GQuEST) as the sign" should go.
- The first row's "VZ-type only if QG" is fine.
- Recommended replacement: "Minimal CQ (TD/DP) predicts loss of BMV coherence in ~10 ms. VZ-sized noise cannot be identified with CQ diffusion: it would add decoherence, is excluded by acceleration-noise data, and lives in different modes."
