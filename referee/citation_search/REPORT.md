# QNEC lattice novelty / citation search (2026-12-21)

## What worked and what did not
- INSPIRE API: blocked by the network proxy via curl (HTTP 403). Through WebFetch the `refersto:arxiv:1701.03196` query came back with unrelated hits (J/psi, barium stars...), so the query was misparsed. **Citation-graph scan NOT done.**
- arXiv export API: blocked. Semantic Scholar citations API: failed.
- Done instead: about 12 web searches plus abstract-page reads. Coverage is keyword search only, so a paper titled without "QNEC/lattice" could be missed.

## Papers read (abstract page or summary only, no full texts)
- 2510.26247 Fliss & Rolph, *Curious QNEIs from QNEC*: analytic. Restates that the 2d QNEC is saturated by Banados (Virasoro coadjoint-orbit) states. Only the first ~15% of the HTML was read.
- 2503.17448 Kibe & Roy, *QNEC in quenched 2d CFTs* (PRD 111, 126009): analytic, no numerics. **Lists spin-chain tests (via the Temperley-Lieb to Virasoro map) as future work.** This is the best evidence that lattice tests were open as of mid-2025.
- 1909.00919 Mezei & Virrueta: QNEC bounds entanglement growth in quenches. Analytic plus holography, no lattice.
- 1910.07594 Malik (QNEC proof for free fermions), 2212.02331 Roy (Renyi QNEC for free fermions), 2007.15025 (Renyi QNEC for free fields; title only): continuum proofs.
- 2212.02609 Swingle & Van Raamsdonk: lattice-regulated numerics on negative energy for a Dirac field. No QNEC.
- 2312.14960 Mandrysch: numerical QEIs for sinh-Gordon (continuum, integrable). No lattice, no QNEC.
- 2510.13961 Franken et al., restricted quantum focusing: analytic (abstract only).
- 2509.01286 Iizuka et al.: review of energy conditions and quantum information (abstract only). **Body not checked; worth skimming for lattice mentions.**
- 2503.21385 Hollands, modular flow and QNEC: mathematical.
- Holographic numerics (title or snippet only): 1710.09837, 1901.04499, 2009.07040 (Ecker et al.). These are numerical but holographic, not lattice.

## Verdict per item
- **(a) Moving wave packet on a free-fermion chain: not found.** The bound holding there is expected from the continuum proof (1910.07594), so it is a sanity check, not a result.
- **(b) Lattice chiral thermal state, R = 1 + (7 pi^2/30) kappa T^2: not found.** Saturation in the continuum is known (the thermal state is a conformal map of the vacuum). The lattice/DOS-curvature correction appears new as far as this search reached.
- **(c) Conformal-kick states on free and XXZ chains, R -> 1: not found as a lattice study.** The continuum statement is known: Wall 1701.03196 shows conformal transformations of the vacuum saturate the 2d strong QNEC, and 2510.26247 says the same for Banados states. So (c) is a lattice check of a known saturation. The new content is the finite-width/lattice approach to R = 1, and the null interaction result.

## Must cite
1701.03196 (Wall), 1506.02669 (BFLW), 1706.09432 (Balakrishnan et al.), 1910.07594 (Malik, free fermions), 2503.17448 (Kibe & Roy: cite for the spin-chain future-work remark), 2510.26247 (saturation by Banados states), 1909.00919. Optional: Ecker et al. (1710.09837/1901.04499) for numerical saturation, and 2212.02609 for lattice negative-energy numerics.

## Still to do before claiming novelty
Run the INSPIRE `refersto` scans for 1701.03196 and 1706.09432 from an unblocked machine (or ask for inspirehep.net to be allowed), and skim the 2509.01286 review. Alternatively, email a QNEC author.
