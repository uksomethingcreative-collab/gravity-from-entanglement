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
