# Corner 2: Verlinde-Zurek jitter vs Oppenheim's trade-off (vz_vs_cq.py). Order of magnitude; not yet refereed.

**Question.** Classical-quantum (CQ) gravity must trade decoherence against classical noise: 4 D2 >= D0^-1, kernel by kernel.
- Is VZ-sized spacetime jitter compatible with that?
- What would it mean for the bead (BMV) experiment?

**Minimal CQ model.** Tilloy-Diosi / Diosi-Penrose kernel, the minimal-decoherence choice.
- Potential noise: E[dPhi dPhi] = hbar G/|x-y| delta(t-s), so the strain-like PSD is about 2 hbar G/(c^4 L).
- Decoherence rate: E_G/hbar.

**Strain-like noise PSD (1/Hz)**

| scale | minimal CQ | VZ (alpha = 1) | ratio |
|---|---|---|---|
| LIGO 4 km | 4e-82 | 3e-43 | 2e-39 |
| GQuEST 5 m | 4e-79 | 3e-43 | 1e-36 |
| BMV 250 um | 7e-75 | 3e-43 | 3e-32 |

The noise CQ gravity is forced to have is tens of orders of magnitude below VZ jitter.

**BMV bead** (1e-14 kg diamond, radius 0.88 um, separation 250 um)
- Minimal CQ (DP, smearing = bead size): decoherence 172/s, so coherence lasts 5.8 ms. BMV needs about 2.5 s.
- CQ with VZ-sized classical noise: the trade-off then allows forced decoherence of about 1e-30 to 1e-27 per second, which is negligible.

## Reading: three distinguishable worlds
| | BMV coherence | BMV entanglement | extra jitter (GQuEST) |
|---|---|---|---|
| branch law (quantum gravity) | kept | yes | VZ-type only if quantum gravity produces it (VZ's own proposal is holographic quantum gravity) |
| minimal CQ (classical + least noise) | lost in ~6 ms | no | none detectable |
| CQ + VZ-sized noise | kept | no | yes |

The third row is the new combination: coherence without entanglement, plus visible jitter. No paper was found linking VZ noise to the CQ trade-off (agent search, not exhaustive).

## Caveats (major)
- **VZ is a quantum-gravity proposal.** Treating its noise as CQ's classical diffusion is a hypothesis, not their model.
- **Mode mismatch.** The trade-off holds mode by mode. VZ noise has its own spatial and temporal structure, concentrated at interferometer scales and frequencies near c/L, while BMV decoherence probes about 1e-4 m and about 1 Hz. Matching 'at the same scale' is crude, and VZ's low-frequency behaviour depends on its IR cutoff.
- **Crude PSDs.** Both are white-noise estimates (VZ about alpha l_p/c; TD about 2 hbar G/(c^4 L)), with O(1) and geometry factors dropped. The printed VZ peak prefactor was not verified.
- **DP is not the general case.** DP for a real crystal with atomic-scale smearing gives faster decoherence. Other CQ kernels (Gaussian, discrete) differ.

# Referee verdict (referee/oppenheim/REPORT.md): row 3 WITHDRAWN
**Minimal-CQ numbers hold up, to a factor of 2.**
- Tilloy-Diosi noise with kappa = 2 is hbar G/(2|x-y|).
- Decoherence for the bead is 86/s in the Diosi-equation convention, or 172/s with Penrose's E_G = 2(...).
- Either way coherence lasts about 6-12 ms, against the ~2.5 s BMV needs.
- Atomic-scale smearing changes this negligibly (3e-8).
- DP with R0 >= 0.54 A is not excluded, and the bead rate is untested.

**The 'CQ + VZ-sized noise' row is wrong.**
1. **Logic error.** In the Newtonian CQ limit the potential noise itself decoheres matter (2307.02557, Sec. 7.1: a decoherence term proportional to sigma^2, with D2 = integral of sigma sigma). That is why TD/DP is the minimum. Extra noise in the modes that resolve the superposition increases decoherence rather than relaxing it. Under the script's own mapping, VZ-sized potential noise dephases the bead at about 1e31/s.
2. **Already excluded.** As potential noise, VZ-sized noise gives about 5e-2 m/s^2/sqrt(Hz) at 1 mm, against about 1e-15 from LISA Pathfinder. It also lies more than 20 orders above the allowed CQ diffusion window (Janse et al.).
3. **Wrong modes and wrong kind of noise.** At BMV scales VZ's differential PSD is suppressed by (omega L/c)^2 to ^4, and VZ is metric (time-delay) noise, not sourced Newtonian-potential noise. Matching the two 'at the same scale' is not meaningful.
4. **Not new anyway.** 'Long coherence needs strong diffusion' is the central claim of Oppenheim et al. 2203.01982. Kafri-Taylor-Milburn covers row 2; Grossardt 2007.05762 covers acceleration-noise limits on BMV.
5. **The 'tens of orders below VZ' headline is a tautology.** The ratio of the two PSDs is just l_p/L.

**Corrected statement.** Minimal CQ gravity predicts BMV loses coherence in about 10 ms. VZ-sized noise cannot be identified with CQ diffusion: it would add decoherence, it is excluded by acceleration-noise data, and it lives in different modes.

**Status of corner 2.** The minimal-CQ BMV estimate is known-type physics (DP rate for a BMV bead). No new result.
